//! Peptides in, the proteins that contain them with one residue substituted out.
//!
//! For peptides that occur in no protein as they are. Such a peptide often comes from an organism
//! whose relatives are in the database, and their version of the protein then differs from it in a
//! residue or two. [`search_all_peptides_one_substitution`] finds the ones that differ in exactly
//! one; `sa_searcher::one_substitution` describes how.
//!
//! # What the caller decides
//!
//! * **Which peptides to search.** Peptides are searched as given, also if they have exact matches.
//!   Those are not among the results, so to get them only for unmatched peptides, run
//!   [`search_all_peptides`](crate::peptide_search::search_all_peptides) first.
//! * **The shortest peptide.** A short peptide is one substitution away from many unrelated
//!   proteins, so its matches mean little. It is also the expensive kind: it matches so often that
//!   only the cutoff ends the search. No minimum is applied here.
//! * **Resource limits**, for the reasons given in [`peptide_search`](crate::peptide_search).

use protein_metadata::ProteinsBackend;
use rayon::prelude::*;
use serde::Serialize;

use crate::{
    array::SuffixArrayBackend,
    peptide_search::{ProteinInfo, prepare_peptides},
    sa_searcher::Searcher,
    suffix_to_protein_index::SuffixToProteinMappingBackend
};

/// Everything found for one peptide with one residue substituted.
#[derive(Debug, Serialize)]
pub struct OneSubstitutionResult<'a> {
    /// The peptide as the caller wrote it, before normalisation.
    pub sequence: &'a str,
    /// The proteins, one entry per place where the peptide matches. Empty only if the cutoff is 0.
    pub proteins: Vec<OneSubstitutionProtein<'a>>,
    /// Whether the match cutoff was hit, meaning `proteins` is a truncated sample rather than the
    /// complete set.
    pub cutoff_used: bool
}

/// A protein that contains the peptide with one residue substituted, and which one.
#[derive(Debug, Serialize)]
pub struct OneSubstitutionProtein<'a> {
    /// The protein, as in an exact search.
    #[serde(flatten)]
    pub protein: ProteinInfo<'a>,
    /// Position in the peptide of the substituted residue, counted from 0.
    pub position: usize,
    /// The residue the protein has there.
    pub residue: char
}

/// Searches the list of `peptides` for proteins that contain them with exactly one residue
/// substituted.
///
/// Nothing is inserted or removed, and proteins with an exact match are not reported for it. Only
/// the twenty standard residues count as a substitution: a protein with an `X` there is no match.
///
/// Returns one result per peptide that matched, in input order. Peptides without a match are left
/// out, and so are those an exact search would leave out: shorter than the sparseness factor, or
/// with a character the index cannot hold.
///
/// # Arguments
/// * `searcher` - The Searcher which contains the protein database
/// * `peptides` - List of peptides to search
/// * `cutoff` - The most matches to return per peptide
/// * `equate_il` - Whether I and L are the same residue. If so, swapping them is no substitution
/// * `tryptic` - Whether to return only tryptic matches, judged on the protein
pub fn search_all_peptides_one_substitution<'a, SA, P, STPM>(
    searcher: &'a Searcher<SA, P, STPM>,
    peptides: &'a [String],
    cutoff: usize,
    equate_il: bool,
    tryptic: bool
) -> Vec<OneSubstitutionResult<'a>>
where
    SA: SuffixArrayBackend,
    P: ProteinsBackend,
    STPM: SuffixToProteinMappingBackend
{
    let prepared = prepare_peptides(peptides, searcher.sa.sample_rate() as usize);
    let queries: Vec<&[u8]> = prepared.iter().map(|(_, peptide)| peptide.as_bytes()).collect();
    let found = searcher.search_all_one_substitution(&queries, cutoff, equate_il, tryptic);

    prepared
        .par_iter()
        .zip(found)
        .filter(|(_, found)| found.cutoff_used || !found.matches.is_empty())
        .map(|((index, _), found)| {
            let starts: Vec<i64> = found.matches.iter().map(|matched| matched.start).collect();
            let proteins = searcher.retrieve_proteins(&starts);
            // Retrieval skips positions outside a protein, and a match never starts on one.
            debug_assert_eq!(proteins.len(), starts.len());

            OneSubstitutionResult {
                sequence: &peptides[*index],
                proteins: proteins
                    .into_iter()
                    .zip(&found.matches)
                    .map(|(protein, matched)| OneSubstitutionProtein {
                        protein: protein.into(),
                        position: matched.offset,
                        residue: matched.residue as char
                    })
                    .collect(),
                cutoff_used: found.cutoff_used
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use protein_metadata::Protein;

    use super::*;
    use crate::{
        peptide_search::search_all_peptides,
        sa_searcher::test_utils::{EXAMPLE_TEXT, Mapping, TestSearcher, build_searcher}
    };

    /// The example proteins `AI`, `CLACVAA`, `AC` and `KCRLY`, the second one with annotations.
    fn searcher() -> TestSearcher {
        let proteins = (0..4u32)
            .map(|i| Protein {
                uniprot_id: format!("P{i}"),
                taxon_id: (i + 1) * 10,
                functional_annotations: if i == 1 {
                    fa_compression::algorithm1::encode("GO:0009279;IPR:IPR016364")
                } else {
                    vec![]
                }
            })
            .collect();
        build_searcher(EXAMPLE_TEXT, proteins, vec![9, 0, 12, 3, 15, 6, 18], 3, Mapping::BitVec)
    }

    fn strings(peptides: &[&str]) -> Vec<String> {
        peptides.iter().map(|peptide| peptide.to_string()).collect()
    }

    #[test]
    fn a_match_has_its_protein_and_the_substitution() {
        let searcher = searcher();
        let peptides = strings(&["CLACVWA"]);
        let results = search_all_peptides_one_substitution(&searcher, &peptides, 10, true, false);

        assert_eq!(
            serde_json::to_value(&results).unwrap(),
            serde_json::json!([{
                "sequence": "CLACVWA",
                "proteins": [{
                    "taxon": 20,
                    "uniprot_accession": "P1",
                    "functional_annotations": "GO:0009279;IPR:IPR016364",
                    "position": 5,
                    "residue": "A"
                }],
                "cutoff_used": false
            }])
        );
    }

    #[test]
    fn results_keep_the_input_order_and_leave_out_what_does_not_match() {
        let searcher = searcher();
        // In turn: a match, an exact match only, nothing, too short, not a peptide, empty, and a
        // match in lower case with a line ending.
        let peptides = strings(&["KCRLW", "CLACVAA", "WWWWW", "AC", "K-RLY", "", "clacvat\n"]);
        let results = search_all_peptides_one_substitution(&searcher, &peptides, 10, true, false);

        let found: Vec<(&str, u32, usize)> =
            results.iter().map(|r| (r.sequence, r.proteins[0].protein.taxon, r.proteins[0].position)).collect();
        assert_eq!(found, [("KCRLW", 40, 4), ("clacvat\n", 20, 6)]);

        let exact = search_all_peptides(&searcher, &peptides, 10, true, false);
        assert_eq!(exact.iter().map(|r| r.sequence).collect::<Vec<_>>(), ["CLACVAA"]);
    }

    #[test]
    fn a_cutoff_of_zero_still_tells_which_peptides_match() {
        let searcher = searcher();
        let peptides = strings(&["CLACVWA", "WWWWW"]);
        let results = search_all_peptides_one_substitution(&searcher, &peptides, 0, true, false);

        assert_eq!(results.len(), 1);
        assert_eq!(results[0].sequence, "CLACVWA");
        assert!(results[0].cutoff_used && results[0].proteins.is_empty());
    }

    #[test]
    fn swapping_i_and_l_counts_only_when_they_differ() {
        let searcher = searcher();
        let peptides = strings(&["KCRIY"]);
        assert!(search_all_peptides_one_substitution(&searcher, &peptides, 10, true, false).is_empty());

        let results = search_all_peptides_one_substitution(&searcher, &peptides, 10, false, false);
        assert_eq!((results[0].proteins[0].position, results[0].proteins[0].residue), (3, 'L'));
    }
}
