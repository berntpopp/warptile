//! Files of alleles.

use warptile_catalog::{AllelesByWindow, allele_window};
use warptile_core::AlleleUid;

/// How the alleles were chosen, in the files of `ld` and in loadings.
pub const CHOICE: &str = "##alleles-chosen-by=";

/// Alleles by the window that has their genotypes.
pub fn by_window<'a>(alleles: impl IntoIterator<Item = &'a AlleleUid>) -> AllelesByWindow {
    let mut out = AllelesByWindow::new();
    for uid in alleles {
        if let Some(window) = allele_window(uid) {
            out.entry(window).or_default().insert(*uid);
        }
    }
    out
}
