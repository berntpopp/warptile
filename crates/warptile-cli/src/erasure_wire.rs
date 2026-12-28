//! Wire encoding and decoding for [`PendingErasure`].

use std::collections::BTreeSet;

use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CallsetId, ContigId, CoreError, GlobalSubjectId};

use super::{
    MAGIC, MAGIC_FORMER, MAGIC_NAMED, MAGIC_VERSIONS, PendingErasure, Replacement, Switch,
};
use crate::store_meta_bin::{decode_alleles_wmeta, encode_alleles_wmeta};

impl PendingErasure {
    pub(super) fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_u8(u8::from(self.shred.is_some()));
        w.write_u64(self.shred.map_or(0, |s| s.0));
        w.write_varint_u64(count(self.subjects.len())?);
        for subject in &self.subjects {
            w.write_u64(subject.0);
        }
        w.write_varint_u64(count(self.stars.len())?);
        for &(contig, pos) in &self.stars {
            w.write_u16(contig.0);
            w.write_u32(pos);
        }
        w.write_varint_u64(count(self.alleles.len())?);
        for uid in &self.alleles {
            w.write_raw(&uid.to_bytes());
        }
        w.write_u8(u8::from(self.replacement.is_some()));
        if let Some(new) = &self.replacement {
            w.write_u64(new.callset.0);
            w.write_u64(new.subject.0);
            w.write_u8(u8::from(new.renames));
            w.write_varint_u64(count(new.sample_name.len())?);
            w.write_raw(new.sample_name.as_bytes());
            w.write_varint_u64(count(new.added.len())?);
            for uid in &new.added {
                w.write_raw(&uid.to_bytes());
            }
        }
        if self.switch.is_none()
            && self.purge.is_none()
            && self.sites.is_empty()
            && self.named.is_empty()
        {
            return encode_frame(MAGIC, w.as_slice());
        }
        w.write_u8(u8::from(self.switch.is_some()));
        if let Some(switch) = &self.switch {
            w.write_varint_u64(count(switch.targets.len())?);
            for callset in &switch.targets {
                w.write_u64(callset.0);
            }
            for alleles in [&switch.wanted, &switch.added] {
                w.write_varint_u64(count(alleles.len())?);
                for uid in alleles {
                    w.write_raw(&uid.to_bytes());
                }
            }
        }
        w.write_u8(u8::from(self.purge.is_some()));
        w.write_u64(self.purge.map_or(0, |c| c.0));
        let former: Vec<&CallsetId> = self.switch.iter().flat_map(|s| &s.former).collect();
        let has_named = !self.named.is_empty();
        if !former.is_empty() || has_named {
            w.write_varint_u64(count(former.len())?);
            for callset in &former {
                w.write_u64(callset.0);
            }
        }
        if has_named {
            w.write_varint_u64(count(self.named.len())?);
            for uid in &self.named {
                w.write_raw(&uid.to_bytes());
            }
        }
        let magic = if has_named {
            MAGIC_NAMED
        } else if !former.is_empty() {
            MAGIC_FORMER
        } else {
            MAGIC_VERSIONS
        };
        w.write_raw(&encode_alleles_wmeta(&self.sites)?);
        encode_frame(magic, w.as_slice())
    }

    pub(super) fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_NAMED, bytes)?;
        let later = [MAGIC_VERSIONS, MAGIC_FORMER, MAGIC_NAMED];
        let later = later.into_iter().find(|magic| bytes.starts_with(magic));
        let magic = later.unwrap_or(MAGIC);
        let mut r = WireCursor::new(decode_frame(magic, bytes)?);
        let shreds = r.read_u8()? != 0;
        let subject = GlobalSubjectId(r.read_u64()?);
        let mut out = Self {
            shred: shreds.then_some(subject),
            ..Self::default()
        };
        for _ in 0..r.read_varint_u64()? {
            out.subjects.insert(GlobalSubjectId(r.read_u64()?));
        }
        for _ in 0..r.read_varint_u64()? {
            out.stars.insert((ContigId(r.read_u16()?), r.read_u32()?));
        }
        for _ in 0..r.read_varint_u64()? {
            out.alleles.insert(AlleleUid::from_bytes(r.read_array()?)?);
        }
        if r.read_u8()? != 0 {
            let callset = CallsetId(r.read_u64()?);
            let subject = GlobalSubjectId(r.read_u64()?);
            let renames = r.read_u8()? != 0;
            let mut name = Vec::new();
            for _ in 0..r.read_varint_u64()? {
                name.push(r.read_u8()?);
            }
            let sample_name = String::from_utf8(name)
                .map_err(|e| CoreError::Codec(format!("pending sample name: {e}")))?;
            let mut added = BTreeSet::new();
            for _ in 0..r.read_varint_u64()? {
                added.insert(AlleleUid::from_bytes(r.read_array()?)?);
            }
            out.replacement = Some(Replacement {
                callset,
                subject,
                sample_name,
                renames,
                added,
            });
        }
        if let Some(version) = later {
            out.decode_versions(
                &mut r,
                version == MAGIC_FORMER || version == MAGIC_NAMED,
                version == MAGIC_NAMED,
            )?;
        }
        Ok(out)
    }

    fn decode_versions(
        &mut self,
        r: &mut WireCursor<'_>,
        has_former: bool,
        has_named: bool,
    ) -> Result<(), CoreError> {
        if r.read_u8()? != 0 {
            let mut switch = Switch::default();
            for _ in 0..r.read_varint_u64()? {
                switch.targets.insert(CallsetId(r.read_u64()?));
            }
            for alleles in [&mut switch.wanted, &mut switch.added] {
                for _ in 0..r.read_varint_u64()? {
                    alleles.insert(AlleleUid::from_bytes(r.read_array()?)?);
                }
            }
            self.switch = Some(switch);
        }
        let purges = r.read_u8()? != 0;
        let callset = CallsetId(r.read_u64()?);
        self.purge = purges.then_some(callset);
        if has_former {
            for _ in 0..r.read_varint_u64()? {
                let callset = CallsetId(r.read_u64()?);
                if let Some(switch) = &mut self.switch {
                    switch.former.insert(callset);
                }
            }
        }
        if has_named {
            for _ in 0..r.read_varint_u64()? {
                self.named.insert(AlleleUid::from_bytes(r.read_array()?)?);
            }
        }
        self.sites = decode_alleles_wmeta(r.read_slice(r.remaining())?)?;
        Ok(())
    }
}

fn count(len: usize) -> Result<u64, CoreError> {
    u64::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "pending erasure count",
    })
}
