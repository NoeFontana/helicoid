//! `so3_chordal_mean`'s records (`0122` decision 6): the samples a record holds, at `S`, the
//! answer as the corpus holds it, and the shipped `so3::chordal_mean`'s answer at both precisions.

use helicoid::{so3, Quat, SO3};
use helicoid_linalg::{Real, Vec3};

use super::scalars;
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// `(Rᵢ, wᵢ)` of a record, exactly at `S`: `q` holds the quaternions `[w, x, y, z]` one after
/// another and `w` the weights, one per quaternion. Each quaternion is moved in as a struct
/// literal, as `so3_act`'s is. Nothing when the record holds no usable input.
pub(crate) fn chordal_inputs<S: Real>(record: &Record) -> Option<Vec<(SO3<S>, S)>> {
    let q = scalars::<S>(record, "q")?;
    let w = scalars::<S>(record, "w")?;
    if w.is_empty() || q.len() != 4 * w.len() {
        return None;
    }
    let samples = q.chunks_exact(4).zip(w).map(|(q, w)| {
        let r = SO3::from_quat_unchecked(Quat {
            w: q[0],
            x: q[1],
            y: q[2],
            z: q[3],
        });
        (r, w)
    });
    Some(samples.collect())
}

/// `(R̄, λ)` as the corpus holds them: `q`, `w` first, and `lambda`.
pub(crate) fn chordal_out<S: Real + Into<f64>>(mean: &SO3<S>, lambda: Vec3<S>) -> Output {
    let q = mean.quat();
    Output::from([
        (
            "q".to_string(),
            [q.w, q.x, q.y, q.z].map(Into::into).to_vec(),
        ),
        ("lambda".to_string(), lambda.0.map(Into::into).to_vec()),
    ])
}

/// The id the shipped subject answers here.
pub(crate) const ID: &str = "so3_chordal_mean";

/// `so3::chordal_mean` of the record's samples at `S`; nothing when it holds no usable input.
pub(crate) fn answer<S: Real + Into<f64>>(record: &Record) -> Output {
    let Some(samples) = chordal_inputs::<S>(record) else {
        return Output::new();
    };
    let (r, lambda) = so3::chordal_mean(samples);
    chordal_out(&r, lambda)
}

#[cfg(test)]
mod tests {
    use helicoid_linalg::Precision;

    use super::ID;
    use crate::conformance::subject::Subject;
    use crate::conformance::{corpus, corpus_dir};
    use crate::seeded::chordal::Chordal;
    use crate::shipped::Helicoid;

    /// The shipped answer is the seeded composition's, `NUMERICS.md` §14's twin, bit for bit on
    /// every record of the corpus at both precisions, `NaN`s included.
    #[test]
    fn the_shipped_mean_is_the_twins_composition_on_the_corpus() -> Result<(), String> {
        let dir = corpus_dir()?;
        let entry = corpus::manifest(&dir)?
            .into_iter()
            .find(|e| e.fn_id == ID)
            .ok_or("no so3_chordal_mean file")?;
        let records = corpus::read(&dir, &entry)?;
        assert!(Helicoid.supports(ID));
        for r in &records {
            let precision = match r.is_f32_stratum() {
                true => Precision::F32,
                false => Precision::F64,
            };
            let (got, want) = (
                Helicoid.eval(ID, r, precision),
                Chordal(None).eval(ID, r, precision),
            );
            assert_eq!(got.keys().collect::<Vec<_>>(), ["lambda", "q"]);
            for (k, v) in &want {
                let bits = |x: &Vec<f64>| x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                assert_eq!(bits(&got[k]), bits(v), "record {} {k}", r.id);
            }
        }
        Ok(())
    }
}
