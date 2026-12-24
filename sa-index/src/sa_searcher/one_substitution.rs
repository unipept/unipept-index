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
//! so that both parts start on a sampled position. If `peptide[s..m]` has at most `k` residues, there
//! is no such offset: the cut is then `s` itself, and `left` is empty.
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
//! possible residue is filled in and `peptide[s..m]` is searched, about 19 searches per offset.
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

use std::{borrow::Cow, collections::VecDeque, iter, ops::Range};

use protein_metadata::ProteinsBackend;
use protein_text::ProteinTextBackend;
use rayon::prelude::*;

use super::{
    BoundSearchResult, MLP_BATCH, ONE_SUBSTITUTION_SCAN_LIMIT, ONE_SUBSTITUTION_TASK, SearchAllSuffixesResult,
    Searcher, VALIDATE_BATCH, normalize_li, tryptic::TrypticQuery
};
use crate::{array::SuffixArrayBackend, suffix_to_protein_index::SuffixToProteinMappingBackend};

/// The residues that count as a substitution. Protein text also holds `B`, `X` and `Z`, which are
/// ambiguous and so no evidence of a difference, and the rare `O` and `U`, which are not looked for.
const STANDARD_RESIDUES: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// The part of a peptide that a [`Lookup`] searches for.
#[derive(Clone, Copy)]
enum Part {
    /// `peptide[anchor..end]`, finding the substitutions from `end` on.
    Left { end: usize },
    /// `peptide[anchor..]`, finding the substitutions before `anchor`.
    Right,
    /// `peptide[anchor..]` with `residue` filled in at `offset`, finding the substitutions there.
    Substituted { offset: usize, residue: u8 }
}

/// One search in the suffix array on behalf of a peptide.
#[derive(Clone, Copy)]
struct Lookup {
    /// Index of the peptide within the task.
    peptide: usize,
    /// The offset in the peptide that lies on the sampled text position.
    anchor: usize,
    part: Part
}

impl Lookup {
    /// The string to search for.
    fn string<'p>(&self, peptide: &'p [u8]) -> Cow<'p, [u8]> {
        match self.part {
            Part::Left { end } => peptide[self.anchor..end].into(),
            Part::Right => peptide[self.anchor..].into(),
            Part::Substituted { offset, residue } => {
                let mut string = peptide[self.anchor..].to_vec();
                string[offset - self.anchor] = residue;
                string.into()
            }
        }
    }

    /// The offsets at which this lookup finds substitutions. Those of the two parts of one alignment
    /// are disjoint, and together they are the whole peptide.
    fn finds(&self, len: usize) -> Range<usize> {
        match self.part {
            Part::Left { end } => end..len,
            Part::Right => 0..self.anchor,
            Part::Substituted { offset, .. } => offset..offset + 1
        }
    }

    /// Adds the lookups that together replace this one, whose part occurs too often.
    ///
    /// Returns whether there are any. A complete part cannot be extended and has to be scanned.
    fn extend_part(&self, peptide: &[u8], sample_rate: usize, equate_il: bool, lookups: &mut VecDeque<Lookup>) -> bool {
        let filled_in = match self.part {
            Part::Left { end } => {
                if end + 1 < peptide.len() {
                    lookups.push_back(Lookup { part: Part::Left { end: end + 1 }, ..*self });
                }
                end..end + 1
            }
            Part::Right if self.anchor >= sample_rate => {
                let anchor = self.anchor - sample_rate;
                if anchor > 0 {
                    lookups.push_back(Lookup { anchor, ..*self });
                }
                anchor..self.anchor
            }
            Part::Right | Part::Substituted { .. } => return false
        };

        let anchor = self.anchor % sample_rate;
        for offset in filled_in {
            for residue in residues_to_fill_in(peptide[offset], equate_il) {
                lookups.push_back(Lookup { anchor, part: Part::Substituted { offset, residue }, ..*self });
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
        // The sampled offset nearest to the middle of what follows the alignment. If two are as near it is
        // the first, so that the cut is always before the end.
        let cut = alignment + (len - alignment + sample_rate - 1) / (2 * sample_rate) * sample_rate;
        let left = Lookup { peptide, anchor: alignment, part: Part::Left { end: cut } };
        let right = Lookup { peptide, anchor: cut, part: Part::Right };
        // A right part from offset 0 is the whole peptide and leaves nothing to find.
        iter::once(left).chain((cut > 0).then_some(right))
    })
}

/// Whether `peptide` differs from the text at `start` in one substitution at an offset in `finds`,
/// and nowhere else.
///
/// The lookup has shown that the other offsets from `anchor` on are equal, up to I and L.
#[inline]
fn is_one_substitution<T: ProteinTextBackend>(
    text: &T,
    start: usize,
    peptide: &[u8],
    anchor: usize,
    finds: Range<usize>,
    equate_il: bool
) -> bool {
    let equal = |offset: usize| {
        let (ours, theirs) = (peptide[offset], text.get(start + offset));
        ours == theirs || (equate_il && normalize_li(ours) == normalize_li(theirs))
    };

    // An unrelated protein has a second difference within a few residues.
    let mut differences = finds.clone().filter(|&offset| !equal(offset));
    let Some(offset) = differences.next() else { return false };
    let unchecked = if equate_il { anchor } else { peptide.len() };
    // The separator between proteins is no residue either, so a match never spans two.
    differences.next().is_none()
        && (0..unchecked).all(|offset| finds.contains(&offset) || equal(offset))
        && STANDARD_RESIDUES.contains(&text.get(start + offset))
}

impl<SA: SuffixArrayBackend, P: ProteinsBackend, STPM: SuffixToProteinMappingBackend> Searcher<SA, P, STPM> {
    /// Finds, for every peptide, the places in the text that differ from it in exactly one residue.
    ///
    /// Exact matches are not reported. The result has one entry per peptide, in order, like that of
    /// [`Self::search_all_matching_suffixes_batched`]. The module docs describe the method.
    ///
    /// # Arguments
    /// * `peptides` - The peptides, in upper case. Each must be at least as long as the sample rate
    ///   of the suffix array, as in the exact search.
    /// * `max_matches` - The most matches to return per peptide.
    /// * `equate_il` - Whether I and L are the same residue, so that swapping them is no
    ///   substitution.
    /// * `tryptic` - Whether to return only matches that trypsin would cut out of the protein. This
    ///   looks at the protein, so a substitution can create or remove a cut site.
    pub(crate) fn search_all_one_substitution(
        &self,
        peptides: &[&[u8]],
        max_matches: usize,
        equate_il: bool,
        tryptic: bool
    ) -> Vec<SearchAllSuffixesResult> {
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
    ) -> Vec<SearchAllSuffixesResult> {
        let sample_rate = self.sa.sample_rate() as usize;
        // The start of every match. One more than `max_matches` shows that there are too many.
        let mut matches: Vec<Vec<i64>> = vec![vec![]; peptides.len()];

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

        loop {
            // A peptide that has more matches than it may return needs no more lookups.
            let batch: Vec<Lookup> = iter::from_fn(|| lookups.pop_front())
                .filter(|lookup| matches[lookup.peptide].len() <= max_matches)
                .take(MLP_BATCH)
                .collect();
            if batch.is_empty() {
                break;
            }

            let strings: Vec<Cow<[u8]>> = batch.iter().map(|lookup| lookup.string(peptides[lookup.peptide])).collect();
            let strings: Vec<&[u8]> = strings.iter().map(|string| &**string).collect();
            let bounds = self.search_bounds_batched(&strings);

            for ((lookup, string), bound) in batch.iter().zip(strings).zip(bounds) {
                let (peptide, matches) = (peptides[lookup.peptide], &mut matches[lookup.peptide]);
                // An earlier lookup of this batch can have reached the cutoff.
                if matches.len() > max_matches {
                    continue;
                }

                let range = match bound {
                    BoundSearchResult::SearchResult((from, to)) => from..to,
                    // An empty part occurs everywhere, but the search calls that no match.
                    BoundSearchResult::NoMatches if string.is_empty() => 0..self.sa.len(),
                    BoundSearchResult::NoMatches => continue
                };
                if range.len() <= scan_limit || !lookup.extend_part(peptide, sample_rate, equate_il, &mut lookups) {
                    self.scan_occurrences(lookup, range, peptide, max_matches, equate_il, tryptic, matches);
                }
            }
        }

        matches
            .into_iter()
            .map(|matches| match matches.len() {
                0 => SearchAllSuffixesResult::NoMatches,
                found if found > max_matches => SearchAllSuffixesResult::truncated(matches, max_matches),
                _ => SearchAllSuffixesResult::SearchResult(matches)
            })
            .collect()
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
        matches: &mut Vec<i64>
    ) {
        let text = self.proteins.text();
        let anchor = lookup.anchor;
        let finds = lookup.finds(peptide.len());

        let mut positions = self.sa.iter_range(range.start, range.end);
        let mut batch = [0usize; VALIDATE_BATCH];

        loop {
            let mut filled = 0;
            for (slot, position) in batch.iter_mut().zip(&mut positions) {
                *slot = position as usize;
                text.prefetch_at((*slot + finds.start).saturating_sub(anchor));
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

                if !is_one_substitution(text, start, peptide, anchor, finds.clone(), equate_il) {
                    continue;
                }
                // The residues at both ends come from the text: either can be the substituted one.
                let query = TrypticQuery::new(tryptic, &[text.get(start), text.get(end - 1)]);
                if !self.check_tryptic_boundaries(text, start, end, query) {
                    continue;
                }

                matches.push(start as i64);
                if matches.len() > max_matches {
                    return;
                }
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
    fn brute_force(text: &str, peptide: &[u8], equate_il: bool, tryptic: bool) -> SearchAllSuffixesResult {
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
            if !STANDARD_RESIDUES.contains(&text[start + offset]) {
                continue;
            }

            let cut = |at: usize| matches!(text[at - 1], b'K' | b'R') && text[at] != b'P';
            let starts_ok = start == 0 || text[start - 1] == b'-' || cut(start);
            let ends_ok = matches!(text[end], b'-' | b'$') || cut(end);
            if !tryptic || (starts_ok && ends_ok) {
                found.push(start as i64);
            }
        }
        if found.is_empty() { SearchAllSuffixesResult::NoMatches } else { SearchAllSuffixesResult::SearchResult(found) }
    }

    /// How many matches there are.
    fn count(result: &SearchAllSuffixesResult) -> usize {
        match result {
            SearchAllSuffixesResult::NoMatches => 0,
            SearchAllSuffixesResult::MaxMatches(matches) | SearchAllSuffixesResult::SearchResult(matches) => {
                matches.len()
            }
        }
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
                        matches_seen += expected.iter().map(count).sum::<usize>();

                        for scan_limit in [0, 2, usize::MAX] {
                            let found =
                                searcher.search_one_substitution(&queries, usize::MAX, equate_il, tryptic, scan_limit);
                            for ((query, found), expected) in queries.iter().zip(&found).zip(&expected) {
                                assert_eq!(
                                    found,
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
                        .filter(|lookup| lookup.anchor % sample_rate == alignment)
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
        // `AAA` differs in one residue from the windows at 3 to 7.
        let searcher = searcher_over_text("CCCCAACAACCCC$", 1);
        let search = |cutoff| searcher.search_all_one_substitution(&[b"AAA"], cutoff, false, false).remove(0);
        let all = search(usize::MAX);
        assert_eq!(all, SearchAllSuffixesResult::SearchResult(vec![3, 4, 5, 6, 7]));
        assert_eq!(search(count(&all)), all);

        for cutoff in 0..count(&all) {
            let short = search(cutoff);
            assert!(count(&short) == cutoff && matches!(short, SearchAllSuffixesResult::MaxMatches(_)));
        }
    }

    /// Which matches are returned at the cutoff depends on the peptide alone, as in the exact search.
    #[test]
    fn a_truncated_result_does_not_depend_on_the_other_peptides() {
        let searcher = searcher_over_text(VARIED_TEXT, 2);
        let peptides = peptides_near(VARIED_TEXT, 2..6);
        let queries: Vec<&[u8]> = peptides.iter().map(Vec::as_slice).collect();

        let together = searcher.search_one_substitution(&queries, 2, false, false, 0);
        assert!(together.iter().filter(|found| matches!(found, SearchAllSuffixesResult::MaxMatches(_))).count() > 100);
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
            assert_eq!(count(&found), 3 * VALIDATE_BATCH);
            assert_eq!(found, brute_force(&text, b"ACDEYGHK", true, true));
        }
    }
}
