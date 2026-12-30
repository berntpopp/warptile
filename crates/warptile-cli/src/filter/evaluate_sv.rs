//! SV `FORMAT` metric (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`) predicate evaluation helpers (#87.3).

use warptile_io::SvFormatMetrics;

use super::super::outcomes::Outcomes;
use super::{NumberField, NumberTest, SiteValues};

impl NumberField {
    pub(super) const fn is_sv_metric(self) -> bool {
        matches!(self, Self::Cn | Self::Qs | Self::Np | Self::Pe | Self::Sr)
    }

    pub(super) fn sv_value(self, m: SvFormatMetrics) -> Option<f64> {
        match self {
            Self::Cn => m.cn.map(f64::from),
            Self::Qs => m.qs.map(f64::from),
            Self::Np => m.np.map(f64::from),
            Self::Pe => m.pe.map(f64::from),
            Self::Sr => m.sr.map(f64::from),
            _ => None,
        }
    }

    pub(super) fn outcome<S: SiteValues + ?Sized>(
        self,
        site: &S,
        test: &NumberTest<f64>,
    ) -> Outcomes {
        if !self.is_sv_metric() {
            return test.outcome(self.value(site));
        }
        let mut saw_any = false;
        for &m in site.sv_metrics() {
            if let Some(v) = self.sv_value(m) {
                saw_any = true;
                if test.outcome(v).is_true() {
                    return Outcomes::TRUE;
                }
            }
        }
        if saw_any {
            Outcomes::FALSE
        } else {
            Outcomes::UNKNOWN
        }
    }

    pub(super) fn is_missing<S: SiteValues + ?Sized>(self, site: &S) -> Outcomes {
        if !self.is_sv_metric() {
            return Outcomes::of(self.value(site).is_nan());
        }
        let present = site
            .sv_metrics()
            .iter()
            .any(|&m| self.sv_value(m).is_some());
        Outcomes::of(!present)
    }
}
