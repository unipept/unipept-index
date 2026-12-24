//! Finding the places in the protein text that differ from a peptide in exactly one residue.
//!
//! # Method
//!
//! Cut the peptide in two. A single substitution falls in one of the parts, so the other part is
//! in the text unchanged. Both parts are looked up as they are, and at each place where one occurs
//! the rest of the peptide is compared with the text.
//!
//! The suffix array holds only every `k`-th text position (`k` is the sample rate), which decides
//! where the cut can be. A match can start at any text position, so the peptide is searched once
//! per *alignment* `s` in `0..k`: the matches in which peptide offset `s` falls on a sampled
//! position. Offsets `s + k`, `s + 2k`, … are then sampled as well, and the cut `c` is one of them,
//! so that both parts start on a sampled position:
//!
//! ```text
//! offset    0 s              c                m
//!           |·|--- left -----|---- right -----|
//! ```
//!
//! * `left`, `peptide[s..c]`, finds the substitutions at `c..m`;
//! * `right`, `peptide[c..m]`, finds those at `0..c`, including the `s` residues before `left`.
//!
//! Every match has one alignment and one substituted offset, so it is found exactly once.
//!
//! # Parts that occur too often
//!
//! A short or common part can occur far too often to look at every place. Above a limit,
//! [`ONE_SUBSTITUTION_SCAN_LIMIT`], the part is made longer: `left` by one residue, `right` by `k`.
//! The longer part no longer finds the substitutions at the residues it took in. For those, each
//! possible residue is filled in and the whole peptide is searched, about 19 searches per offset.
//! Extending `right` ends at `peptide[s..m]`, and extending `left` ends when no offset remains.
//!
//! The limit changes the time a search takes and never its answer, apart from which matches are
//! returned when there are more than the cutoff.
//!
//! # I and L
//!
//! The suffix array is sorted with every L read as I, so a lookup never tells them apart. When they
//! are to be different residues, the comparison with the text decides, and swapping one for the
//! other is a substitution like any other.

use std::{collections::VecDeque, ops::Range};

use protein_metadata::ProteinsBackend;
use protein_text::ProteinTextBackend;
use rayon::prelude::*;

use super::{
    BoundSearchResult, MLP_BATCH, ONE_SUBSTITUTION_SCAN_LIMIT, ONE_SUBSTITUTION_TASK, Searcher, VALIDATE_BATCH,
    normalize_li, tryptic::TrypticQuery
};
use crate::{array::SuffixArrayBackend, suffix_to_protein_index::SuffixToProteinMappingBackend};

/// The residues that count as a substitution. Protein text also holds `B`, `O`, `U`, `X` and `Z`;
/// an unknown or ambiguous residue is no evidence of a difference, so a match cannot use one.
const STANDARD_RESIDUES: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// One place in the text that differs from the peptide in exactly one residue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct OneSubstitutionMatch {
    /// Text position at which the match starts.
    pub start: i64,
    /// Offset in the peptide of the substituted residue.
    pub offset: usize,
    /// The residue the protein has there.
    pub residue: u8
}

/// The matches of one peptide, ordered by text position.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct OneSubstitutionMatches {
    /// The matches, each text position at most once.
    pub matches: Vec<OneSubstitutionMatch>,
    /// Whether there were more matches than the cutoff, so that `matches` is a sample.
    pub cutoff_used: bool
}

/// What a [`Lookup`] searches for.
#[derive(Clone, Copy)]
enum Part {
    /// `peptide[start..end]`, finding the substitutions from `end` on.
    Left { start: usize, end: usize },
    /// `peptide[start..]`, finding the substitutions before `start`.
    Right { start: usize },
    /// `peptide[start..]` with `residue` filled in at `offset`, finding the substitutions there.
    Substituted { start: usize, offset: usize, residue: u8 }
}

/// One search in the suffix array on behalf of a peptide.
#[derive(Clone, Copy)]
struct Lookup {
    /// Index of the peptide within the task.
    peptide: usize,
    part: Part
}

impl Lookup {
    /// Appends the string to search for to `buffer`.
    fn write_to(&self, peptide: &[u8], buffer: &mut Vec<u8>) {
        match self.part {
            Part::Left { start, end } => buffer.extend_from_slice(&peptide[start..end]),
            Part::Right { start } => buffer.extend_from_slice(&peptide[start..]),
            Part::Substituted { start, offset, residue } => {
                let written = buffer.len();
                buffer.extend_from_slice(&peptide[start..]);
                buffer[written + offset - start] = residue;
            }
        }
    }

    /// The offset in the peptide that lies on the sampled text position.
    fn anchor(&self) -> usize {
        match self.part {
            Part::Left { start, .. } | Part::Right { start } | Part::Substituted { start, .. } => start
        }
    }

    /// The offsets at which this lookup finds substitutions. Those of all lookups of one alignment
    /// are disjoint, and together they are the whole peptide.
    fn finds(&self, len: usize) -> Range<usize> {
        match self.part {
            Part::Left { end, .. } => end..len,
            Part::Right { start } => 0..start,
            Part::Substituted { offset, .. } => offset..offset + 1
        }
    }

    /// The offsets at which the text is known to equal the peptide, up to I and L.
    fn known(&self, len: usize) -> Range<usize> {
        match self.part {
            Part::Left { start, end } => start..end,
            Part::Right { start } => start..len,
            // The text has the substituted residue here, so nothing is taken as known.
            Part::Substituted { .. } => 0..0
        }
    }

    /// Adds the lookups that together replace this one, whose part occurs too often.
    ///
    /// Returns whether there are any. A complete part cannot be extended and has to be scanned.
    fn extend_part(&self, peptide: &[u8], sample_rate: usize, equate_il: bool, lookups: &mut VecDeque<Lookup>) -> bool {
        let (start, filled_in) = match self.part {
            Part::Left { start, end } => {
                if end + 1 < peptide.len() {
                    lookups.push_back(Lookup { part: Part::Left { start, end: end + 1 }, ..*self });
                }
                (start, end..end + 1)
            }
            Part::Right { start } if start >= sample_rate => {
                let extended = start - sample_rate;
                if extended > 0 {
                    lookups.push_back(Lookup { part: Part::Right { start: extended }, ..*self });
                }
                (start % sample_rate, extended..start)
            }
            Part::Right { .. } | Part::Substituted { .. } => return false
        };

        for offset in filled_in {
            for residue in residues_to_fill_in(peptide[offset], equate_il) {
                lookups.push_back(Lookup { part: Part::Substituted { start, offset, residue }, ..*self });
            }
        }
        true
    }
}

/// The residues to look up in place of `original`. The array reads L as I, so I stands for both.
///
/// If I and L are different residues, `original` itself is looked up when it is one of them: that
/// finds the places that have the other.
fn residues_to_fill_in(original: u8, equate_il: bool) -> impl Iterator<Item = u8> {
    let original = normalize_li(original);
    STANDARD_RESIDUES
        .iter()
        .copied()
        .filter(move |&residue| residue != b'L' && (residue != original || (residue == b'I' && !equate_il)))
}

/// The first lookups for a peptide of `len` residues: a left and a right part per alignment.
fn first_lookups(peptide: usize, len: usize, sample_rate: usize) -> impl Iterator<Item = Lookup> {
    (0..sample_rate.min(len)).flat_map(move |alignment| {
        // The sampled offset nearest to the middle of what follows the alignment.
        let steps = (len - alignment + sample_rate) / (2 * sample_rate);
        let mut cut = alignment + steps * sample_rate;
        if cut >= len {
            cut -= sample_rate;
        }

        let left = Lookup { peptide, part: Part::Left { start: alignment, end: cut } };
        let right = Lookup { peptide, part: Part::Right { start: cut } };
        // A right part from offset 0 is the whole peptide and leaves nothing to find.
        [Some(left), (cut > 0).then_some(right)].into_iter().flatten()
    })
}

/// Compares `peptide` with the text at `start` and returns the offset and residue of the only
/// difference, or `None` if there is no difference, more than one, or one that is no substitution.
///
/// `known` are the offsets that are equal up to I and L. The comparison starts next to them, where
/// an unrelated protein differs within a few residues.
#[inline]
fn only_difference<T: ProteinTextBackend>(
    text: &T,
    start: usize,
    peptide: &[u8],
    known: Range<usize>,
    equate_il: bool
) -> Option<(usize, u8)> {
    let recheck = if equate_il { 0..0 } else { known.clone() };
    let mut difference = None;

    for offset in (known.end..peptide.len()).chain((0..known.start).rev()).chain(recheck) {
        let (ours, theirs) = (peptide[offset], text.get(start + offset));
        if ours == theirs || (equate_il && normalize_li(ours) == normalize_li(theirs)) {
            continue;
        }
        if difference.is_some() {
            return None;
        }
        difference = Some((offset, theirs));
    }

    // The separator between proteins is no residue either, so a match never spans two.
    difference.filter(|(_, residue)| STANDARD_RESIDUES.contains(residue))
}

impl<SA: SuffixArrayBackend, P: ProteinsBackend, STPM: SuffixToProteinMappingBackend> Searcher<SA, P, STPM> {
    /// Finds, for every peptide, the places in the text that differ from it in exactly one residue.
    ///
    /// Exact matches are not reported. The result has one entry per peptide, in order. The module
    /// docs describe the method.
    ///
    /// # Arguments
    /// * `peptides` - The peptides, in upper case. Each must be at least as long as the sample rate
    ///   of the suffix array, as in the exact search.
    /// * `max_matches` - The most matches to return per peptide.
    /// * `equate_il` - Whether I and L are the same residue, so that swapping them is no
    ///   substitution.
    /// * `tryptic` - Whether to return only matches that trypsin would cut out of the protein. This
    ///   looks at the protein, so a substitution can create or remove a cut site.
    pub fn search_all_one_substitution(
        &self,
        peptides: &[&[u8]],
        max_matches: usize,
        equate_il: bool,
        tryptic: bool
    ) -> Vec<OneSubstitutionMatches> {
        peptides
            .par_chunks(ONE_SUBSTITUTION_TASK)
            .flat_map(|chunk| {
                self.search_one_substitution(chunk, max_matches, equate_il, tryptic, ONE_SUBSTITUTION_SCAN_LIMIT)
            })
            .collect()
    }

    /// The single-threaded search behind [`Self::search_all_one_substitution`].
    fn search_one_substitution(
        &self,
        peptides: &[&[u8]],
        max_matches: usize,
        equate_il: bool,
        tryptic: bool,
        scan_limit: usize
    ) -> Vec<OneSubstitutionMatches> {
        let sample_rate = self.sa.sample_rate() as usize;
        let mut results = vec![OneSubstitutionMatches::default(); peptides.len()];

        // First in, first out: the lookups of a peptide are then done in the same order whatever the other
        // peptides are, so that they do not decide which of its matches come before the cutoff.
        let mut lookups: VecDeque<Lookup> = peptides
            .iter()
            .enumerate()
            .flat_map(|(index, peptide)| {
                debug_assert!(peptide.len() >= sample_rate, "a peptide is shorter than the sample rate {sample_rate}");
                first_lookups(index, peptide.len(), sample_rate)
            })
            .collect();

        let mut batch: Vec<Lookup> = Vec::with_capacity(MLP_BATCH);
        let mut buffer: Vec<u8> = Vec::new();
        let mut spans: Vec<Range<usize>> = Vec::with_capacity(MLP_BATCH);

        loop {
            batch.clear();
            buffer.clear();
            spans.clear();
            while batch.len() < MLP_BATCH
                && let Some(lookup) = lookups.pop_front()
            {
                // This peptide has all the matches it may return.
                if results[lookup.peptide].cutoff_used {
                    continue;
                }
                let from = buffer.len();
                lookup.write_to(peptides[lookup.peptide], &mut buffer);
                spans.push(from..buffer.len());
                batch.push(lookup);
            }
            if batch.is_empty() {
                break;
            }

            let strings: Vec<&[u8]> = spans.iter().map(|span| &buffer[span.clone()]).collect();
            let bounds = self.search_bounds_batched(&strings);

            for ((lookup, string), bound) in batch.iter().zip(&strings).zip(&bounds) {
                // An earlier lookup of this batch can have reached the cutoff.
                if results[lookup.peptide].cutoff_used {
                    continue;
                }

                let range = match bound {
                    BoundSearchResult::SearchResult((from, to)) => *from..*to,
                    // An empty part occurs everywhere, but the search calls that no match.
                    BoundSearchResult::NoMatches if string.is_empty() => 0..self.sa.len(),
                    BoundSearchResult::NoMatches => continue
                };

                let peptide = peptides[lookup.peptide];
                if range.len() <= scan_limit || !lookup.extend_part(peptide, sample_rate, equate_il, &mut lookups) {
                    let result = &mut results[lookup.peptide];
                    self.scan_occurrences(lookup, range, peptide, max_matches, equate_il, tryptic, result);
                }
            }
        }

        for result in &mut results {
            result.matches.sort_unstable();
        }
        results
    }

    /// Compares the peptide with the text at every occurrence of a part, and collects the matches
    /// the lookup is there to find.
    ///
    /// Works in batches, like the exact search: the text of a whole batch is requested before any
    /// of it is read.
    #[allow(clippy::too_many_arguments)]
    fn scan_occurrences(
        &self,
        lookup: &Lookup,
        range: Range<usize>,
        peptide: &[u8],
        max_matches: usize,
        equate_il: bool,
        tryptic: bool,
        result: &mut OneSubstitutionMatches
    ) {
        let text = self.proteins.text();
        let anchor = lookup.anchor();
        let finds = lookup.finds(peptide.len());
        let known = lookup.known(peptide.len());

        let mut positions = self.sa.iter_range(range.start, range.end);
        let mut batch = [0usize; VALIDATE_BATCH];

        loop {
            let mut filled = 0;
            for (slot, position) in batch.iter_mut().zip(&mut positions) {
                *slot = position as usize;
                // The first residue after the known part, or the first one before it.
                text.prefetch_at(if known.end < peptide.len() {
                    *slot - anchor.min(*slot) + known.end
                } else {
                    slot.saturating_sub(1)
                });
                filled += 1;
            }
            if filled == 0 {
                return;
            }

            for &position in &batch[..filled] {
                // The peptide would stick out of the text.
                if position < anchor || position - anchor + peptide.len() > text.len() {
                    continue;
                }
                let (start, end) = (position - anchor, position - anchor + peptide.len());

                let Some((offset, residue)) = only_difference(text, start, peptide, known.clone(), equate_il) else {
                    continue;
                };
                // The residues at both ends come from the text: either can be the substituted one.
                let query = TrypticQuery::new(tryptic, &[text.get(start), text.get(end - 1)]);
                if !finds.contains(&offset) || !self.check_tryptic_boundaries(text, start, end, query) {
                    continue;
                }

                if result.matches.len() == max_matches {
                    result.cutoff_used = true;
                    return;
                }
                result.matches.push(OneSubstitutionMatch { start: start as i64, offset, residue });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sa_searcher::test_utils::{EXAMPLE_TEXT, TRYPTIC_FIXTURE, searcher_over_text};

    /// Proteins with repeats, near-repeats, I/L swaps and non-standard residues.
    const VARIED_TEXT: &str =
        "MKAILRPEPTIDEKAAAAAAAK-MKALIRPEPTLDEKAAAXAAAK-RPEPTIDER-PEPTVDEKUILBK-KKKKRRRR-ACDIKACDLKACEIK$";

    /// The definition: every window of the text, compared residue by residue.
    fn brute_force(text: &str, peptide: &[u8], equate_il: bool, tryptic: bool) -> Vec<OneSubstitutionMatch> {
        let text = text.as_bytes();
        let mut found = Vec::new();
        for start in 0..(text.len() + 1).saturating_sub(peptide.len()) {
            let end = start + peptide.len();
            let differences: Vec<usize> = (0..peptide.len())
                .filter(|&i| {
                    let (ours, theirs) = (peptide[i], text[start + i]);
                    let same_il = matches!((ours, theirs), (b'I', b'L') | (b'L', b'I'));
                    ours != theirs && !(equate_il && same_il)
                })
                .collect();
            let &[offset] = differences.as_slice() else { continue };
            let residue = text[start + offset];
            if !STANDARD_RESIDUES.contains(&residue) {
                continue;
            }

            let cut = |at: usize| matches!(text[at - 1], b'K' | b'R') && text[at] != b'P';
            let starts_ok = start == 0 || text[start - 1] == b'-' || cut(start);
            let ends_ok = matches!(text[end], b'-' | b'$') || cut(end);
            if !tryptic || (starts_ok && ends_ok) {
                found.push(OneSubstitutionMatch { start: start as i64, offset, residue });
            }
        }
        found
    }

    /// Every window of the text that lies in one protein, and each with one or two residues changed.
    fn peptides_near(text: &str, lengths: Range<usize>) -> Vec<Vec<u8>> {
        let mut peptides = Vec::new();
        for len in lengths {
            for (i, window) in text.as_bytes().windows(len).enumerate() {
                if !window.iter().all(u8::is_ascii_uppercase) {
                    continue;
                }
                peptides.push(window.to_vec());
                for changes in 1..=2 {
                    let mut changed = window.to_vec();
                    for change in 0..changes {
                        changed[(i + change * 2) % len] = STANDARD_RESIDUES[(i * 7 + change) % 20];
                    }
                    peptides.push(changed);
                }
            }
        }
        peptides.sort();
        peptides.dedup();
        peptides
    }

    /// The central test: every setting, over sparse and full arrays, with and without a k-mer
    /// table, and with limits that make every part, some parts and no part be extended.
    #[test]
    fn agrees_with_a_scan_of_the_whole_text() {
        let mut matches_seen = 0;
        for text in [EXAMPLE_TEXT, TRYPTIC_FIXTURE, VARIED_TEXT] {
            for sparseness in 1..=4u8 {
                let peptides = peptides_near(text, sparseness as usize..10);
                let queries: Vec<&[u8]> = peptides.iter().map(Vec::as_slice).collect();

                for with_table in [false, true] {
                    let mut searcher = searcher_over_text(text, sparseness);
                    if with_table {
                        searcher.build_kmer_table(3);
                    }
                    for (equate_il, tryptic) in [(false, false), (false, true), (true, false), (true, true)] {
                        let expected: Vec<_> =
                            queries.iter().map(|query| brute_force(text, query, equate_il, tryptic)).collect();
                        matches_seen += expected.iter().map(Vec::len).sum::<usize>();

                        for scan_limit in [0, 2, usize::MAX] {
                            let found =
                                searcher.search_one_substitution(&queries, usize::MAX, equate_il, tryptic, scan_limit);
                            for ((query, found), expected) in queries.iter().zip(&found).zip(&expected) {
                                assert!(!found.cutoff_used);
                                assert_eq!(
                                    &found.matches,
                                    expected,
                                    "peptide={} sparseness={sparseness} table={with_table} equate_il={equate_il} \
                                     tryptic={tryptic} scan_limit={scan_limit}",
                                    String::from_utf8_lossy(query)
                                );
                            }
                        }
                    }
                }
            }
        }
        assert!(matches_seen > 1000, "the fixtures hardly match anything: {matches_seen}");
    }

    #[test]
    fn the_parts_of_every_alignment_find_each_offset_once() {
        for sample_rate in 1..=5 {
            for len in sample_rate..40 {
                let lookups: Vec<Lookup> = first_lookups(0, len, sample_rate).collect();
                for alignment in 0..sample_rate {
                    let mut offsets: Vec<usize> = lookups
                        .iter()
                        .filter(|lookup| lookup.anchor() % sample_rate == alignment)
                        .flat_map(|lookup| lookup.finds(len))
                        .collect();
                    offsets.sort_unstable();
                    assert_eq!(offsets, (0..len).collect::<Vec<_>>(), "len={len} sample_rate={sample_rate}");
                }
            }
        }
    }

    #[test]
    fn the_cutoff_marks_a_truncated_result_only() {
        // `AAA` differs in one residue from the windows at 4, 5 and 6.
        let searcher = searcher_over_text("CCCCAACAACCCC$", 1);
        let all = searcher.search_all_one_substitution(&[b"AAA"], usize::MAX, false, false).remove(0);
        let count = all.matches.len();
        assert!(count >= 2 && !all.cutoff_used);

        let exact = searcher.search_all_one_substitution(&[b"AAA"], count, false, false).remove(0);
        assert_eq!(exact, all);

        let short = searcher.search_all_one_substitution(&[b"AAA"], count - 1, false, false).remove(0);
        assert!(short.cutoff_used);
        assert_eq!(short.matches.len(), count - 1);
        assert!(short.matches.iter().all(|found| all.matches.contains(found)));
    }

    /// Which matches are returned at the cutoff depends on the peptide alone, as in the exact search.
    #[test]
    fn a_truncated_result_does_not_depend_on_the_other_peptides() {
        let searcher = searcher_over_text(VARIED_TEXT, 2);
        let peptides = peptides_near(VARIED_TEXT, 2..6);
        let queries: Vec<&[u8]> = peptides.iter().map(Vec::as_slice).collect();

        let together = searcher.search_one_substitution(&queries, 2, false, false, 0);
        assert!(together.iter().filter(|found| found.cutoff_used).count() > 100);
        for (query, found) in queries.iter().zip(&together) {
            let alone = searcher.search_one_substitution(&[query], 2, false, false, 0).remove(0);
            assert_eq!(found, &alone, "peptide={}", String::from_utf8_lossy(query));
        }
    }

    /// More occurrences than one batch of the scan holds.
    #[test]
    fn a_scan_continues_past_its_first_batch() {
        let text = format!("{}$", vec!["ACDEFGHK"; 3 * VALIDATE_BATCH].join("-"));
        let searcher = searcher_over_text(&text, 3);
        for scan_limit in [0, usize::MAX] {
            let found = searcher.search_one_substitution(&[b"ACDEYGHK"], usize::MAX, true, true, scan_limit).remove(0);
            assert_eq!(found.matches, brute_force(&text, b"ACDEYGHK", true, true));
            assert_eq!(found.matches.len(), 3 * VALIDATE_BATCH);
        }
    }
}
