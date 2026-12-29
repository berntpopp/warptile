//! Coverage in several levels at once, for conditions such as `depth >= 20`.

use std::sync::{Arc, Mutex};

use warptile_analytics::{DepthLevelChange, DepthLevels};
use warptile_catalog::MAX_DEPTH_LEVELS;
use warptile_core::{CoreError, WINDOW_SIZE_BP};

use super::{Coverage, read_window};
use crate::store_sites::SiteFile;

struct PartLevels {
    file: Mutex<SiteFile>,
    /// How many of the wanted levels a stored number of reached levels stands for.
    reached: Vec<u8>,
    /// The tracks that are target regions, which reach every level.
    targets: Vec<bool>,
    first_track: u32,
}

impl Coverage {
    /// The coverage as the number of `levels`, which ascend, that a subject reaches. A level that a
    /// file does not have counts from its next higher one on.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are more than [`MAX_DEPTH_LEVELS`].
    pub fn into_levels(self, levels: &[u32]) -> Result<DepthLevels, CoreError> {
        let all = u8::try_from(levels.len()).ok();
        let all = all.filter(|n| *n <= MAX_DEPTH_LEVELS).ok_or_else(|| {
            CoreError::Codec(format!(
                "conditions on the depth can use at most {MAX_DEPTH_LEVELS} levels"
            ))
        })?;
        let track_of = self.track_numbers();
        let starts = self.first_tracks();
        let parts = self.parts.into_iter().zip(starts);
        let parts = parts.map(|(part, first_track)| {
            let wanted = |stored: &u32| levels.iter().take_while(|l| *l <= stored).count();
            let wanted = part.header.levels.iter().map(wanted);
            let wanted = wanted.map(|n| u8::try_from(n).unwrap_or(all));
            PartLevels {
                reached: [0].into_iter().chain(wanted).collect(),
                targets: part.header.tracks.iter().map(|t| t.targets).collect(),
                file: Mutex::new(part.blocks),
                first_track,
            }
        });
        let parts: Arc<[PartLevels]> = parts.collect();
        Ok(DepthLevels::new(track_of, move |window| {
            let base = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
            let mut out = Vec::new();
            for part in parts.iter() {
                for (index, changes) in read_window(&part.file, window)? {
                    let track = u32::try_from(index).unwrap_or(u32::MAX);
                    let track = part.first_track.saturating_add(track);
                    let is_target = part.targets.get(index).is_some_and(|t| *t);
                    let mut before = 0;
                    for (offset, stored) in changes {
                        let reached = if is_target && stored > 0 {
                            all
                        } else {
                            let reached = part.reached.get(usize::from(stored));
                            reached.copied().ok_or_else(|| {
                                CoreError::Codec("damaged coverage block".to_owned())
                            })?
                        };
                        if reached != before {
                            before = reached;
                            out.push(DepthLevelChange {
                                pos: base.saturating_add(offset),
                                track,
                                reached,
                            });
                        }
                    }
                }
            }
            out.sort_unstable();
            Ok(out)
        }))
    }
}
