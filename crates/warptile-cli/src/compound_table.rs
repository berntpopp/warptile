//! Persons with two alleles of a gene, and the lines about them.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::ops::Range;
use std::sync::Arc;

use warptile_catalog::{AlleleCarrier, CarriedAllele, CarriedCopies, allele_linear_locus};
use warptile_core::{AlleleUid, CallsetId, GlobalSubjectId};

use crate::annotation_layer::Gene;
use crate::compound_pairs::{
    Counts, Evidence, Het, InParent, Origin, Pairs, Relation, is_spanned_by_del,
    sv_reciprocal_overlap_80,
};
use crate::compound_phase::PhaseSource;

/// Alleles that one line names. `--pairs` has all.
const LISTED: usize = 100;
/// Lines of a part of a gene.
const LINES_OF_PART: usize = 1 << 12;

pub const PERSON_HEADER: &str = "SAMPLE\tGENE\tGENE_ID\tCHROM\tSTART\tEND\tCLASS\tEVIDENCE\tHOM\tHEMI\
                                 \tHET\tTRANS\tPOSSIBLE\tCIS\tVARIANTS\n";
pub const PAIR_HEADER: &str = "SAMPLE\tGENE\tGENE_ID\tCHROM\tPOS_1\tREF_1\tALT_1\tORIGIN_1\tPOS_2\t\
                               REF_2\tALT_2\tORIGIN_2\tRELATION\tEVIDENCE\n";

/// A selected allele and who has it.
#[derive(Debug)]
pub struct Site {
    pub pos: u32,
    pub ref_bases: Vec<u8>,
    pub alt_bases: Vec<u8>,
    pub carried: CarriedAllele,
}

impl Site {
    const fn uid(&self) -> &AlleleUid {
        &self.carried.allele_uid
    }

    fn span(&self) -> Option<u32> {
        allele_linear_locus(self.uid()).map(|(_, _, span)| span)
    }

    fn write(&self, out: &mut String, separator: char) {
        // Formatting into a `String` cannot fail.
        let _ = write!(
            out,
            "{}{separator}{}{separator}{}",
            u64::from(self.pos).saturating_add(1),
            String::from_utf8_lossy(&self.ref_bases),
            String::from_utf8_lossy(&self.alt_bases),
        );
    }
}

/// What the genotypes of a person say about a gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Class {
    /// Both copies have the same allele.
    Hom,
    /// The only copy has an allele.
    Hemi,
    Trans,
    Possible,
    Cis,
}

impl Class {
    /// Those that `--genes` counts.
    pub const COUNTED: [Self; 4] = [Self::Hom, Self::Hemi, Self::Trans, Self::Possible];

    pub const fn name(self) -> &'static str {
        match self {
            Self::Hom => "hom",
            Self::Hemi => "hemi",
            Self::Trans => "trans",
            Self::Possible => "possible",
            Self::Cis => "cis",
        }
    }
}

/// The persons to look for.
pub struct Cohort {
    /// `None` for all.
    pub persons: Option<BTreeSet<GlobalSubjectId>>,
    /// Father and mother, if they are in the store.
    pub parents: HashMap<GlobalSubjectId, [Option<GlobalSubjectId>; 2]>,
    pub names: HashMap<GlobalSubjectId, String>,
}

impl Cohort {
    fn origin(&self, child: GlobalSubjectId, allele: &CarriedAllele) -> Origin {
        let Some(parents) = self.parents.get(&child) else {
            return Origin::Unknown;
        };
        let [father, mother] = parents.map(|parent| {
            let Some(parent) = parent else {
                return InParent::Unknown;
            };
            let carriers = &allele.carriers;
            let place = carriers.binary_search_by_key(&parent, |c| c.subject);
            match place.ok().and_then(|i| carriers.get(i)) {
                Some(carrier) => match carrier.copies {
                    CarriedCopies::Both | CarriedCopies::Only => InParent::Always,
                    CarriedCopies::One | CarriedCopies::Impossible => InParent::Has,
                },
                None if allele.uncertain.binary_search(&parent).is_ok() => InParent::Unknown,
                None => InParent::Lacks,
            }
        });
        Origin::of(father, mother)
    }
}

/// A person with something to report. Numbers are positions in the alleles of the gene.
#[derive(Debug, Default)]
pub struct Person {
    subject: Option<GlobalSubjectId>,
    hom: Vec<usize>,
    hemi: Vec<usize>,
    hets: Vec<(usize, AlleleCarrier)>,
}

/// The selected alleles of one gene and its candidates.
pub struct GeneCarriers {
    pub gene: u32,
    /// Ascending by position.
    pub sites: Vec<Arc<Site>>,
    pub persons: Vec<Person>,
    /// Heterozygous genotypes where the person has one copy, which are left out.
    pub impossible: u64,
}

impl GeneCarriers {
    pub fn new(gene: u32, mut sites: Vec<Arc<Site>>, cohort: &Cohort) -> Self {
        sites.sort_by(|a, b| {
            let key = |s: &Arc<Site>| (s.pos, *s.uid());
            key(a).cmp(&key(b))
        });
        let mut persons: BTreeMap<GlobalSubjectId, Person> = BTreeMap::new();
        let mut impossible = 0_u64;
        for (nth, site) in sites.iter().enumerate() {
            for carrier in &site.carried.carriers {
                let subject = carrier.subject;
                let is_wanted = cohort.persons.as_ref().is_none_or(|p| p.contains(&subject));
                if !is_wanted {
                    continue;
                }
                let person = persons.entry(subject).or_default();
                person.subject = Some(subject);
                match carrier.copies {
                    CarriedCopies::Both => person.hom.push(nth),
                    CarriedCopies::Only => person.hemi.push(nth),
                    CarriedCopies::One => person.hets.push((nth, *carrier)),
                    CarriedCopies::Impossible => impossible = impossible.saturating_add(1),
                }
            }
        }
        for person in persons.values_mut() {
            // 1. Deduplicate same-type symbolic SVs with >= 80% reciprocal overlap so they count
            //    as 1 hit rather than a false compound-het double hit.
            let mut deduped_hets: Vec<(usize, AlleleCarrier)> =
                Vec::with_capacity(person.hets.len());
            for &(nth, carrier) in &person.hets {
                let Some(site) = sites.get(nth) else {
                    continue;
                };
                let cur = (site.pos, site.alt_bases.as_slice(), site.span());
                let dup = deduped_hets.iter().any(|&(prev_nth, _)| {
                    sites.get(prev_nth).is_some_and(|prev| {
                        sv_reciprocal_overlap_80(
                            (prev.pos, prev.alt_bases.as_slice(), prev.span()),
                            cur,
                        )
                    })
                });
                if !dup {
                    deduped_hets.push((nth, carrier));
                }
            }
            person.hets = deduped_hets;

            // 2. A `1/1` SNV/indel under a heterozygous symbolic `<DEL>` is hemizygous in trans
            //    with the deletion; promote it into `hets` (`other_deleted = true`) so it reports
            //    a clean `trans` (`genotype`) SNV+DEL pair instead of hiding as `hom`.
            if let Some(subject) = person.subject
                && !person.hom.is_empty()
                && !person.hets.is_empty()
            {
                let mut kept_hom = Vec::with_capacity(person.hom.len());
                let mut promoted = Vec::new();
                for &nth in &person.hom {
                    let spanned = sites.get(nth).is_some_and(|site| {
                        person.hets.iter().any(|&(h_nth, _)| {
                            sites.get(h_nth).is_some_and(|del| {
                                is_spanned_by_del(
                                    site.pos,
                                    &site.alt_bases,
                                    del.pos,
                                    &del.alt_bases,
                                    del.span(),
                                )
                            })
                        })
                    });
                    if spanned
                        && let Some(site) = sites.get(nth)
                        && let Ok(idx) = site
                            .carried
                            .carriers
                            .binary_search_by_key(&subject, |c| c.subject)
                        && let Some(&carrier) = site.carried.carriers.get(idx)
                    {
                        promoted.push((
                            nth,
                            AlleleCarrier {
                                copies: CarriedCopies::One,
                                other_deleted: true,
                                ..carrier
                            },
                        ));
                    } else {
                        kept_hom.push(nth);
                    }
                }
                if !promoted.is_empty() {
                    person.hom = kept_hom;
                    person.hets.extend(promoted);
                    person.hets.sort_unstable_by_key(|&(nth, _)| nth);
                }
            }
        }
        let has_two = |p: &Person| !p.hom.is_empty() || !p.hemi.is_empty() || p.hets.len() > 1;
        Self {
            gene,
            sites,
            persons: persons.into_values().filter(has_two).collect(),
            impossible,
        }
    }

    /// First and last position.
    pub fn part(&self) -> Option<(u32, u32)> {
        Some((self.sites.first()?.pos, self.sites.last()?.pos))
    }

    /// Capsules to read for the phase sets.
    pub fn missing_phase(&self, phase: &PhaseSource<'_>) -> BTreeSet<CallsetId> {
        let mut out = BTreeSet::new();
        let part = self.part().unwrap_or_default();
        for person in &self.persons {
            let phased = person.hets.iter();
            let phased = phased.filter(|(_, c)| phase.is_perhaps_phased(c));
            if phased.clone().count() > 1 {
                out.extend(phased.filter_map(|(_, c)| phase.missing_for_phase(c, part)));
            }
        }
        out
    }

    /// Capsules to read for the source lines of alleles near each other.
    pub fn missing_lines(&self, phase: &PhaseSource<'_>, cohort: &Cohort) -> BTreeSet<CallsetId> {
        let mut out = BTreeSet::new();
        let part = self.part().unwrap_or_default();
        for person in &self.persons {
            let mut missing = person.hets.iter();
            let missing: BTreeSet<CallsetId> = missing
                .by_ref()
                .filter_map(|(_, c)| phase.missing_for_line(c, part))
                .collect();
            if !missing.is_empty() && self.pairs(person, phase, cohort).asks_for_lines() {
                out.extend(missing);
            }
        }
        out
    }

    fn pairs<'a>(
        &'a self,
        person: &Person,
        phase: &'a PhaseSource<'_>,
        cohort: &Cohort,
    ) -> Pairs<'a> {
        let hets = person.hets.iter().filter_map(|(nth, carrier)| {
            let site = self.sites.get(*nth)?;
            Some(Het {
                pos: site.pos,
                ref_bases: &site.ref_bases,
                alt_bases: &site.alt_bases,
                span: site.span(),
                origin: cohort.origin(carrier.subject, &site.carried),
                phase: phase.phase(carrier, site.uid()),
                other_deleted: carrier.other_deleted,
                line: phase.line(carrier, site.uid()),
            })
        });
        Pairs::new(hets.collect())
    }

    /// Splits the persons into parts of about the same work, at least one, and gives the lines that
    /// each can have.
    pub fn parts(&self, wanted: Wanted) -> Vec<(Range<usize>, usize)> {
        let mut out = Vec::new();
        let (mut start, mut lines) = (0_usize, 0_usize);
        for (nth, person) in self.persons.iter().enumerate() {
            let hets = person.hets.len();
            let pairs = hets.saturating_mul(hets) / 2;
            lines = lines.saturating_add(if wanted.pairs { pairs.max(1) } else { 1 });
            if lines >= LINES_OF_PART {
                let end = nth.saturating_add(1);
                out.push((start..end, lines));
                (start, lines) = (end, 0);
            }
        }
        if lines > 0 || out.is_empty() {
            out.push((start..self.persons.len(), lines));
        }
        out
    }

    /// Lines about some of the persons.
    pub fn report(
        &self,
        persons: Range<usize>,
        place: &Place<'_>,
        phase: &PhaseSource<'_>,
        cohort: &Cohort,
        wanted: Wanted,
    ) -> Report {
        let mut out = Report::default();
        for person in self.persons.get(persons).unwrap_or_default() {
            let Some(subject) = person.subject else {
                continue;
            };
            let pairs = self.pairs(person, phase, cohort);
            let counts = pairs.counts();
            out.contradictions = out.contradictions.saturating_add(counts.contradictions);
            let class = if !person.hom.is_empty() {
                Class::Hom
            } else if !person.hemi.is_empty() {
                Class::Hemi
            } else if counts.of(Relation::Trans) > 0 {
                Class::Trans
            } else if counts.of(Relation::Possible) > 0 {
                Class::Possible
            } else {
                Class::Cis
            };
            if class == Class::Possible {
                let lost = person.hets.iter().filter(|(_, c)| phase.is_lost(c));
                out.lost_phase = out.lost_phase.saturating_add(u64::from(lost.count() > 1));
            }
            if class == Class::Cis && !wanted.cis {
                continue;
            }
            out.classes.push((subject, class));
            let name = cohort.names.get(&subject);
            let name = name.map_or_else(|| format!("id:{}", subject.0), Clone::clone);
            let start = format!("{name}\t{}\t", place.columns());
            self.push_person(&mut out.persons, &start, person, &pairs, (class, &counts));
            if wanted.pairs {
                push_pairs(&mut out.pairs, &start, &pairs, wanted.cis);
            }
        }
        out
    }

    fn push_person(
        &self,
        out: &mut String,
        start: &str,
        person: &Person,
        pairs: &Pairs<'_>,
        (class, counts): (Class, &Counts),
    ) {
        let homs = person.hom.iter().map(|nth| (*nth, "hom"));
        let hemis = person.hemi.iter().map(|nth| (*nth, "hemi"));
        let hets = person.hets.iter().map(|(nth, _)| *nth);
        let hets = hets.zip(pairs.hets.iter().map(|het| het.origin.name()));
        let mut alleles: Vec<(usize, &str)> = homs.chain(hemis).chain(hets).collect();
        alleles.sort_unstable();
        let pos = |entry: Option<&(usize, &str)>| {
            let site = entry.and_then(|(nth, _)| self.sites.get(*nth));
            site.map_or(0, |s| u64::from(s.pos).saturating_add(1))
        };
        let evidence: Vec<&str> = counts.evidence().map(Evidence::name).collect();
        let _ = write!(
            out,
            "{start}{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
            pos(alleles.first()),
            pos(alleles.last()),
            class.name(),
            if evidence.is_empty() {
                ".".to_owned()
            } else {
                evidence.join(",")
            },
            person.hom.len(),
            person.hemi.len(),
            person.hets.len(),
            counts.of(Relation::Trans),
            counts.of(Relation::Possible),
            counts.of(Relation::Cis),
        );
        for (i, (nth, state)) in alleles.iter().take(LISTED).enumerate() {
            if let Some(site) = self.sites.get(*nth) {
                out.push_str(if i == 0 { "" } else { "," });
                site.write(out, ':');
                let _ = write!(out, ":{state}");
            }
        }
        if alleles.len() > LISTED {
            let _ = write!(out, ",+{}", alleles.len().saturating_sub(LISTED));
        }
        out.push('\n');
    }
}

fn push_pairs(out: &mut String, start: &str, pairs: &Pairs<'_>, cis: bool) {
    let push_het = |out: &mut String, het: &Het<'_>| {
        let _ = write!(
            out,
            "{}\t{}\t{}\t{}\t",
            u64::from(het.pos).saturating_add(1),
            String::from_utf8_lossy(het.ref_bases),
            String::from_utf8_lossy(het.alt_bases),
            het.origin.name(),
        );
    };
    for (i, a) in pairs.hets.iter().enumerate() {
        for (j, b) in pairs.hets.iter().enumerate().skip(i.saturating_add(1)) {
            let (relation, evidence) = pairs.relation(i, j);
            if relation == Relation::Cis && !cis {
                continue;
            }
            out.push_str(start);
            push_het(out, a);
            push_het(out, b);
            let _ = writeln!(out, "{}\t{}", relation.name(), evidence.name());
        }
    }
}

/// Which lines to write.
#[derive(Debug, Clone, Copy)]
pub struct Wanted {
    pub cis: bool,
    pub pairs: bool,
}

/// A gene on a contig.
#[derive(Clone, Copy)]
pub struct Place<'a> {
    pub gene: &'a Gene,
    pub contig: &'a str,
}

impl Place<'_> {
    /// `GENE`, `GENE_ID` and `CHROM`.
    pub fn columns(&self) -> String {
        let id = if self.gene.id.is_empty() {
            "."
        } else {
            &self.gene.id
        };
        format!("{}\t{id}\t{}", self.gene.symbol, self.contig)
    }
}

/// Result for one gene.
#[derive(Debug, Default)]
pub struct Report {
    pub persons: String,
    pub pairs: String,
    pub classes: Vec<(GlobalSubjectId, Class)>,
    /// Pairs for which the parents and the phase disagree.
    pub contradictions: u64,
    /// Persons in the class `possible` whose phase sets are not stored.
    pub lost_phase: u64,
}
