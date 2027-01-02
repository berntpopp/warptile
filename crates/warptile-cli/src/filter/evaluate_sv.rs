//! SV `FORMAT` metric (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`) fields (#87.3).

use warptile_io::SvFormatMetrics;

use super::NumberField;

impl NumberField {
    pub(super) const fn is_sv_metric(self) -> bool {
        matches!(self, Self::Cn | Self::Qs | Self::Np | Self::Pe | Self::Sr)
    }

    /// Value for one carrier, `NaN` if missing.
    pub(super) fn sv_value(self, m: SvFormatMetrics) -> f64 {
        let value = match self {
            Self::Cn => m.cn.map(f64::from),
            Self::Qs => m.qs.map(f64::from),
            Self::Np => m.np.map(f64::from),
            Self::Pe => m.pe.map(f64::from),
            Self::Sr => m.sr.map(f64::from),
            _ => None,
        };
        value.unwrap_or(f64::NAN)
    }
}
