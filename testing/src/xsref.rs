use core::fmt::{Debug, LowerExp};
use std::fs;
use std::io::Error as IOError;
use std::path::PathBuf;

use num_complex::{Complex, c64};

use crate::{ExtendedErrorArg, extended_absolute_error, extended_relative_error, wobble_rtol};

pub trait TestOutputValue: ExtendedErrorArg + Copy + LowerExp {
    const MIN_POSITIVE: f64 = f64::MIN_POSITIVE;
    /// Whether the value has an imaginary part
    const COMPLEX: bool = false;

    /// The real and imaginary parts
    fn parts(self) -> [f64; 2];

    fn format(&self) -> String {
        format!("{self:.5e}")
    }
}

impl TestOutputValue for f32 {
    const MIN_POSITIVE: f64 = f32::MIN_POSITIVE as f64;

    #[inline]
    fn parts(self) -> [f64; 2] {
        [f64::from(self), 0.0]
    }
}

impl TestOutputValue for f64 {
    #[inline]
    fn parts(self) -> [f64; 2] {
        [self, 0.0]
    }
}

impl TestOutputValue for Complex<f64> {
    const COMPLEX: bool = true;

    #[inline]
    fn parts(self) -> [f64; 2] {
        [self.re, self.im]
    }
}

pub trait TestOutput: Copy + Debug {
    type Value: TestOutputValue;

    fn from_row(row: &[f64]) -> Self;

    fn values(&self) -> Vec<Self::Value>;

    /// All outputs NaN
    #[inline]
    fn nan() -> Self {
        Self::from_row(&[f64::NAN; 8])
    }

    fn format(&self) -> String {
        let values = self.values();
        if values.len() == 1 {
            values[0].format()
        } else {
            format!(
                "({})",
                values
                    .iter()
                    .map(Self::Value::format)
                    .collect::<Vec<_>>()
                    .join(", ")
            )
        }
    }
}

impl TestOutput for f32 {
    type Value = f32;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        row[0] as f32
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        vec![*self]
    }
}

impl TestOutput for f64 {
    type Value = f64;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        row[0]
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        vec![*self]
    }
}

impl TestOutput for Complex<f64> {
    type Value = Complex<f64>;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        c64(row[0], row[1])
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        vec![*self]
    }
}

impl TestOutput for (f64, f64) {
    type Value = f64;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        (row[0], row[1])
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        vec![self.0, self.1]
    }
}

impl TestOutput for (Complex<f64>, Complex<f64>) {
    type Value = Complex<f64>;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        (c64(row[0], row[1]), c64(row[2], row[3]))
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        vec![self.0, self.1]
    }
}

impl TestOutput for (f64, f64, f64, f64) {
    type Value = f64;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        (row[0], row[1], row[2], row[3])
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        vec![self.0, self.1, self.2, self.3]
    }
}

impl TestOutput for (Complex<f64>, Complex<f64>, Complex<f64>, Complex<f64>) {
    type Value = Complex<f64>;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        (c64(row[0], row[1]), c64(row[2], row[3]), c64(row[4], row[5]), c64(row[6], row[7]))
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        vec![self.0, self.1, self.2, self.3]
    }
}

impl<V: TestOutputValue + TestOutput<Value = V>, const N: usize> TestOutput for [V; N] {
    type Value = V;

    #[inline]
    fn from_row(row: &[f64]) -> Self {
        let width = 1 + usize::from(V::COMPLEX);
        core::array::from_fn(|i| V::from_row(&row[i * width..]))
    }

    #[inline]
    fn values(&self) -> Vec<Self::Value> {
        self.to_vec()
    }

    #[inline]
    fn nan() -> Self {
        [V::nan(); N]
    }
}

/// How the reference of an output was derived
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Status {
    /// xsref's reference, with xsref's tolerance
    Legacy,
    /// Computed independently of xsf
    Computed,
    /// Fixed by a convention, e.g. NaN outside of the domain
    Convention,
    /// Computed like `Computed`, but xsf-rust is known to return the rule's value instead, so
    /// the check against the reference must fail
    Gap,
}

impl TryFrom<u8> for Status {
    type Error = TestError;

    #[inline]
    fn try_from(status: u8) -> Result<Self, TestError> {
        match status {
            0 => Ok(Self::Legacy),
            1 => Ok(Self::Computed),
            2 => Ok(Self::Convention),
            3 => Ok(Self::Gap),
            _ => Err(TestError::DataFormat),
        }
    }
}

/// How an output is compared with its reference
#[derive(Clone, Copy, Debug)]
struct Check {
    tol: f64,
    /// The scale of the absolute error, or 0 for none
    scale: f64,
    status: Status,
}

impl Check {
    /// A legacy output has no scale; any other one has a finite tolerance, and a scale that is
    /// 0 or positive and finite
    fn is_valid(&self) -> bool {
        let finite = 0.0..f64::INFINITY;
        match self.status {
            Status::Legacy => self.scale == 0.0,
            _ => finite.contains(&self.tol) && finite.contains(&self.scale),
        }
    }

    /// The error of an output if it fails, for the smallest relative tolerance `rtol_min`
    fn failure<T: TestOutputValue>(&self, actual: T, expected: T, rtol_min: f64) -> Option<f64> {
        // the error can't tell +inf from `f64::MAX`, or -0 from +0
        let zeros = matches!(self.status, Status::Convention | Status::Gap);
        if self.status != Status::Legacy && !same_class(actual, expected, zeros) {
            return Some(f64::INFINITY);
        }
        let error = table_error(actual, expected, self.scale);
        let rtol = (4.0 * self.tol.max(f64::EPSILON)).max(rtol_min);
        // (a gap must still fail at its reference)
        let rtol = if self.status == Status::Gap {
            rtol
        } else {
            wobble_rtol(rtol)
        };
        (error.is_nan() || error > rtol).then_some(error)
    }
}

/// A subnormal reference component requires a nonzero result of the same sign.
/// The metric also checks the relative error of a finite component next to a NaN or an infinity.
/// Use the extended absolute error over a nonzero `scale` where that is smaller.
fn table_error<T: TestOutputValue>(actual: T, expected: T, scale: f64) -> f64 {
    let [re, im] = expected.parts();
    let [a_re, a_im] = actual.parts();
    for (a, e) in [(a_re, re), (a_im, im)] {
        if e != 0.0
            && e.abs() < T::MIN_POSITIVE
            && (a == 0.0 || a.is_sign_negative() != e.is_sign_negative())
        {
            return f64::INFINITY;
        }
    }
    let error = extended_relative_error(actual, expected);
    let error = if !re.is_finite() && im.is_finite() {
        error.max(extended_relative_error(a_im, im))
    } else if !im.is_finite() && re.is_finite() {
        error.max(extended_relative_error(a_re, re))
    } else {
        error
    };
    if scale == 0.0 {
        error
    } else {
        error.min(extended_absolute_error(actual, expected) / scale)
    }
}

/// Whether each part of `actual` is in the class of that of `expected`: NaN, an infinity of the
/// same sign, or finite. With `zeros`, a zero of the same sign is a class of its own.
pub(crate) fn same_class<T: TestOutputValue>(actual: T, expected: T, zeros: bool) -> bool {
    (actual.parts().into_iter().zip(expected.parts())).all(|(a, e)| {
        if e.is_nan() {
            a.is_nan()
        } else if e.is_infinite() || zeros && e == 0.0 {
            a.to_bits() == e.to_bits()
        } else {
            a.is_finite() && !(zeros && a == 0.0)
        }
    })
}

#[derive(Debug)]
struct TestCase<T: TestOutput> {
    r#in: Vec<f64>,
    out: T,
    /// The value of each output that a rule fixes (what xsf-rust returns on a gap)
    rule: T,
    /// The check of each output
    checks: Vec<Check>,
}

#[derive(Debug)]
#[allow(dead_code)]
enum TestError {
    Io(IOError),
    DataFormat,
}

impl From<IOError> for TestError {
    #[inline]
    fn from(err: IOError) -> Self {
        TestError::Io(err)
    }
}

/// A table of `tests/data/xsref`, whose format is described in the README.md there
#[derive(Debug)]
struct Table {
    n_in: usize,
    n_out: usize,
    n_tol: usize,
    /// The number of rule values per row, which is `n_out` or 0
    n_rules: usize,
    /// The number of `f64`s per row
    width: usize,
    /// The inputs, outputs, tolerances, scales (if any), and rule values (if any) of each row
    /// (row-major)
    values: Vec<f64>,
    /// The check of each output of each row (row-major)
    checks: Vec<Check>,
}

impl Table {
    const MAGIC: &[u8] = b"XSFT";
    const VERSION: u32 = 1;
    const HEADER_LEN: usize = 20;
    /// The header flag for a status byte per logical output, after the row flags
    const STATUS: u16 = 1;
    /// The header flag for an error scale per logical output, after the tolerances
    const SCALES: u16 = 2;
    /// The header flag for the rule values (like the outputs), after the scales
    const RULES: u16 = 4;
    /// The row flag for a reference that is xsf's own value (xsref's `fallback`)
    const FALLBACK: u8 = 1;

    fn parse(bytes: &[u8]) -> Result<Self, TestError> {
        let (header, data) = bytes
            .split_at_checked(Self::HEADER_LEN)
            .ok_or(TestError::DataFormat)?;
        let u16_at = |i: usize| u16::from_le_bytes([header[i], header[i + 1]]);
        let u32_at = |i: usize| u32::from_le_bytes(header[i..i + 4].try_into().unwrap());

        let flags = u16_at(18);
        if &header[..4] != Self::MAGIC
            || u32_at(4) != Self::VERSION
            || flags & !(Self::STATUS | Self::SCALES | Self::RULES) != 0
            || flags & Self::RULES != 0 && flags & Self::STATUS == 0
        {
            return Err(TestError::DataFormat);
        }
        let n_rows = u32_at(8) as usize;
        let [n_in, n_out, n_tol] = [12, 14, 16].map(|i| usize::from(u16_at(i)));
        let scaled = flags & Self::SCALES != 0;
        let n_status = if flags & Self::STATUS == 0 { 0 } else { n_tol };
        let n_rules = if flags & Self::RULES == 0 { 0 } else { n_out };
        let width = n_in + n_out + n_tol * (1 + usize::from(scaled)) + n_rules;

        // each row has its `f64` values, a flags byte, and the status bytes (if any)
        let len = n_rows
            .checked_mul(width * size_of::<f64>() + 1 + n_status)
            .and_then(|n| n.checked_add(Self::HEADER_LEN));
        if n_rows == 0 || n_tol == 0 || len != Some(bytes.len()) {
            return Err(TestError::DataFormat);
        }
        let (values, rest) = data.split_at(n_rows * width * size_of::<f64>());
        let (row_flags, status) = rest.split_at(n_rows);
        if row_flags.iter().any(|&flags| flags & !Self::FALLBACK != 0) {
            return Err(TestError::DataFormat);
        }

        let values = values
            .chunks_exact(size_of::<f64>())
            .map(|x| f64::from_le_bytes(x.try_into().unwrap()))
            .collect::<Vec<_>>();
        let mut checks = Vec::with_capacity(n_rows * n_tol);
        for (r, row) in values.chunks_exact(width).enumerate() {
            let (tols, scales) = row[n_in + n_out..width - n_rules].split_at(n_tol);
            for (i, &tol) in tols.iter().enumerate() {
                let check = Check {
                    tol,
                    scale: scales.get(i).copied().unwrap_or(0.0),
                    // without the status bytes, every reference is xsref's
                    status: status.get(r * n_tol + i).copied().unwrap_or(0).try_into()?,
                };
                // a gap needs the rule's value
                if !check.is_valid() || check.status == Status::Gap && n_rules == 0 {
                    return Err(TestError::DataFormat);
                }
                checks.push(check);
            }
        }
        Ok(Self {
            n_in,
            n_out,
            n_tol,
            n_rules,
            width,
            values,
            checks,
        })
    }

    /// The inputs, outputs, rule values (the outputs, without any), and checks of each row
    fn rows(&self) -> impl Iterator<Item = (&[f64], &[f64], &[f64], &[Check])> {
        (self.values.chunks_exact(self.width))
            .zip(self.checks.chunks_exact(self.n_tol))
            .map(|(row, checks)| {
                let (inputs, rest) = row.split_at(self.n_in);
                let outputs = &rest[..self.n_out];
                let rules = if self.n_rules == 0 {
                    outputs
                } else {
                    &row[self.width - self.n_rules..]
                };
                (inputs, outputs, rules, checks)
            })
    }

    fn test_cases<T: TestOutput>(&self) -> Vec<TestCase<T>> {
        self.rows()
            .map(|(inputs, outputs, rules, checks)| TestCase {
                r#in: inputs.to_vec(),
                out: T::from_row(outputs),
                rule: T::from_row(rules),
                checks: checks.to_vec(),
            })
            .collect()
    }
}

#[inline]
fn load_testcases<T: TestOutput>(name: &str, sig: &str) -> Result<Vec<TestCase<T>>, TestError> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../tests/data/xsref")
        .join(name)
        .join(format!("{sig}.bin"));
    Ok(Table::parse(&fs::read(path)?)?.test_cases())
}

/// `f(n)` if `x` is an integer below 2^63 in magnitude that fits in an `N`, and NaN otherwise,
/// like in xsf for the integer arguments that it takes as `double`
#[inline]
pub fn with_int<N: TryFrom<i64>, T: TestOutput>(x: f64, f: impl FnOnce(N) -> T) -> T {
    if x.fract() == 0.0 && x.abs() < 2f64.powi(63) {
        N::try_from(x as i64).map_or_else(|_| T::nan(), f)
    } else {
        T::nan()
    }
}

/// The smallest relative tolerance of the legacy output `i` of a test case, for where xsref's
/// reference is less accurate than its tolerance; infinite if the reference is wrong
fn rtol_min(name: &str, x: &[f64], i: usize) -> f64 {
    match name {
        // the references for even m are xsf's values, which differ by up to 1e-7 (unverified,
        // presumably from `fcoef`, scipy/xsf#343)
        "msm1" if x[0] % 2.0 == 0.0 => 2e-7,
        "msm2" if x[0] % 2.0 == 0.0 => 2e-13,
        // the references of the derivatives are xsf's inaccurate values
        "pbvv" if i == 1 && x[0] > 0.0 && x[1] == 10.0 => 1e-8,
        // the references of V' are xsf's wrong values (scipy/xsf#374)
        "pbvv" if i == 1 && x[0] > 0.0 && x[1] == -10.0 => f64::INFINITY,
        // xsf returns NaN for orders above the AMOS limit of 2^51 and a real z = x[1] + x[2] i,
        // where Y_v is infinite
        "cyl_bessel_y" if x.len() == 3 && x[0].abs() > 2f64.powi(51) && x[2] == 0.0 => {
            f64::INFINITY
        },
        // the reference is off by 3e-11 (Arb): AMOS loses ~eps |z| of the phase here, and an ulp
        // of the platform's cbrt in `unhj` moves Y_v by 2e-11
        "cyl_bessel_y" if x == [-1_008.459_838_867_187_5, 16_229.25, 0.0] => 1e-10,
        _ => 0.0,
    }
}

/// The smallest relative tolerance of a test case where the function is ill-conditioned, for
/// any reference
fn rtol_ill_conditioned(name: &str, x: &[f64]) -> f64 {
    match name {
        // sin(pi v) of the reflection for large |v|
        "cyl_bessel_i" if x[0] < -100.0 && x[0].fract() != 0.0 => 5e-15 * x[0].abs(),
        // an ulp of p moves f by 2.9e-15
        "fdtri" if x == [0.1, 1.0, 0.875_675_166_963_210_6] => 5e-15,
        _ => 0.0,
    }
}

#[inline]
pub fn test<T, F>(name: &str, signature: &str, test_fn: F)
where
    T: TestOutput,
    F: Fn(&[f64]) -> T,
{
    let cases = load_testcases::<T>(name, signature).unwrap();
    // (as `dyn`, so that `check` is compiled once per `T`, and not for each table)
    match check(name, &cases, &test_fn as &dyn Fn(&[f64]) -> T) {
        Ok(0) => {},
        Ok(known_gaps) => println!("{name} {signature}: {known_gaps} known gaps"),
        Err(message) => panic!("{message}"),
    }
}

/// The number of known gaps if `test_fn` passes the test cases of the table `name`, or else the
/// worst failure, or the first gap that closed
fn check<T, F>(name: &str, cases: &[TestCase<T>], test_fn: F) -> Result<usize, String>
where
    T: TestOutput,
    F: Fn(&[f64]) -> T,
{
    let mut failed = 0;
    let mut known_gaps = 0;
    let mut closed_gaps = Vec::new();
    let mut worst_err = -1.0;
    let mut worst_in = Vec::new();
    let mut worst_actual = String::new();
    let mut worst_expect = String::new();

    for (row, case) in cases.iter().enumerate() {
        let actual = test_fn(&case.r#in);
        let values = actual.values();
        assert_eq!(values.len(), case.checks.len(), "{name}: a tolerance per output");

        // like in xsf, each output has its own tolerance
        let error = (values
            .iter()
            .zip(case.out.values())
            .zip(&case.checks)
            .zip(case.rule.values())
            .enumerate())
        .filter_map(|(i, (((&actual, expected), check), rule))| {
            let mut rtol = rtol_ill_conditioned(name, &case.r#in);
            if check.status == Status::Legacy {
                rtol = rtol.max(rtol_min(name, &case.r#in, i));
            }
            let failure = check.failure(actual, expected, rtol);
            if check.status == Status::Gap {
                // a gap must not pass on the reference, and must still return the rule's value
                const RULE: Check = Check {
                    tol: 0.0,
                    scale: 0.0,
                    status: Status::Convention,
                };
                if failure.is_none() {
                    closed_gaps.push(row);
                    return None;
                }
                let wrong = RULE.failure(actual, rule, 0.0);
                known_gaps += usize::from(wrong.is_none());
                return wrong.map(|error| (error, true));
            }
            failure.map(|error| (error, false))
        })
        // the largest error, and whether it is that of a rule
        .reduce(|a, b| if b.0 > a.0 || a.0.is_nan() { b } else { a });

        if let Some((error, by_rule)) = error {
            failed += 1;
            if error > worst_err {
                worst_err = error;
                worst_in = case.r#in.clone();
                worst_actual = actual.format();
                let expected = if by_rule { &case.rule } else { &case.out };
                worst_expect = expected.format();
            }
        }
    }
    let total = cases.len();
    assert!(total > 0, "{name}: no test cases");
    if failed > 0 {
        Err(format!(
            "{name}: {failed}/{total} tests failed, worst case for {worst_in:?} \
            (actual={worst_actual}; desired={worst_expect}; error={worst_err:.2e})",
        ))
    } else if let Some(row) = closed_gaps.first() {
        Err(format!(
            "{name}: gap closed at row {row} ({} outputs in all): replace the rule in \
            tools/tables/mapping.py by a computed reference (add an `Override` where xsf still \
            differs) and regenerate the table",
            closed_gaps.len(),
        ))
    } else {
        Ok(known_gaps)
    }
}

#[cfg(test)]
mod tests {
    use num_complex::{Complex, c64};

    use super::{Check, Status, Table, TestError, TestOutput, check, table_error};

    /// A file with the dimensions `n_in, n_out, n_tol`, the header `flags`, and `rows` of
    /// `(values, row flags, statuses)`
    fn file(dims: [u16; 3], flags: u16, rows: &[(&[f64], u8, &[u8])]) -> Vec<u8> {
        let mut bytes = Table::MAGIC.to_vec();
        bytes.extend(Table::VERSION.to_le_bytes());
        bytes.extend(u32::try_from(rows.len()).unwrap().to_le_bytes());
        bytes.extend(dims.into_iter().chain([flags]).flat_map(u16::to_le_bytes));
        for (row, _, _) in rows {
            bytes.extend(row.iter().flat_map(|x| x.to_le_bytes()));
        }
        bytes.extend(rows.iter().map(|&(_, flags, _)| flags));
        bytes.extend(rows.iter().flat_map(|&(_, _, status)| status));
        bytes
    }

    /// Whether `test_fn` passes a one-row table with an input, `expected`, and its check
    fn passes<T: TestOutput>(name: &str, expected: &[f64], check: Check, test_fn: T) -> bool {
        let row = [&[1.0], expected, &[check.tol, check.scale]].concat();
        let n_out = u16::try_from(expected.len()).unwrap();
        let flags = Table::STATUS | Table::SCALES;
        let table = file([1, n_out, 1], flags, &[(&row, 0, &[check.status as u8])]);
        let cases = Table::parse(&table).unwrap().test_cases::<T>();
        super::check(name, &cases, |_| test_fn).is_ok()
    }

    #[test]
    fn test_table_singleton_bits() {
        // one row: an input, two complex outputs, and their tolerances
        let nan = f64::from_bits(0xfff8_0000_dead_beef);
        let row = [-0.0, 1.5, nan, -2.0, f64::INFINITY, 1e-16, 2.5e-13];
        let table = Table::parse(&file([1, 4, 2], 0, &[(&row, Table::FALLBACK, &[])])).unwrap();

        let rows = table.rows().collect::<Vec<_>>();
        assert_eq!(rows.len(), 1);
        let (inputs, outputs, rules, checks) = rows[0];
        let bits = |x: &[f64]| x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(inputs), bits(&row[..1]));
        assert_eq!(bits(outputs), bits(&row[1..5]));
        assert_eq!(bits(rules), bits(outputs));
        assert_eq!(bits(&checks.iter().map(|c| c.tol).collect::<Vec<_>>()), bits(&row[5..]));
        // without the optional sections, the outputs are xsref's and have no scale
        assert!(
            checks
                .iter()
                .all(|c| c.status == Status::Legacy && c.scale == 0.0)
        );
    }

    #[test]
    fn test_table_sections() {
        // an input, two outputs, their tolerances, and their scales
        let rows = [
            [1.0, 2.0, 3.0, 1e-16, f64::INFINITY, 0.0, 0.0],
            [4.0, f64::NAN, 5.0, 0.0, 2e-15, 0.0, 8.0],
        ];
        let status = [Status::Computed, Status::Legacy, Status::Convention, Status::Computed];
        for flags in 0..4 {
            let (has_status, has_scales) = (flags & Table::STATUS != 0, flags == 3);
            let n = if flags & Table::SCALES == 0 { 5 } else { 7 };
            let rows = rows.map(|mut row| {
                // without a status, the outputs are legacy ones, which have no scale
                row[6] = if has_scales { row[6] } else { 0.0 };
                row
            });
            let bytes = status.map(|s| s as u8);
            let (status0, status1) = if has_status {
                bytes.split_at(2)
            } else {
                Default::default()
            };
            let bytes =
                file([1, 2, 2], flags, &[(&rows[0][..n], 0, status0), (&rows[1][..n], 1, status1)]);
            assert_eq!(bytes.len(), 20 + 2 * (8 * n + 1 + status0.len()));

            let cases = Table::parse(&bytes).unwrap().test_cases::<(f64, f64)>();
            assert_eq!((&cases[0].r#in, cases[0].out), (&vec![1.0], (2.0, 3.0)));
            let checks =
                [cases[0].checks[0], cases[0].checks[1], cases[1].checks[0], cases[1].checks[1]];
            assert_eq!(checks.map(|c| c.tol), [1e-16, f64::INFINITY, 0.0, 2e-15]);
            assert_eq!(
                checks.map(|c| c.scale),
                [0.0, 0.0, 0.0, if has_scales { 8.0 } else { 0.0 }]
            );
            assert_eq!(
                checks.map(|c| c.status),
                if has_status {
                    status
                } else {
                    [Status::Legacy; 4]
                }
            );
        }
    }

    #[test]
    fn test_table_invalid() {
        let valid = file([1, 1, 1], 0, &[(&[1.0, 2.0, 0.0], 0, &[]), (&[3.0, 4.0, 0.0], 0, &[])]);
        assert!(Table::parse(&valid).is_ok());

        let invalid = |edit: fn(&mut Vec<u8>)| {
            let mut bytes = valid.clone();
            edit(&mut bytes);
            matches!(Table::parse(&bytes), Err(TestError::DataFormat))
        };
        // truncated, wrong magic, unknown version, unknown header flags, unknown row flags
        assert!(invalid(|b| _ = b.pop()));
        assert!(invalid(|b| b.truncate(Table::HEADER_LEN - 1)));
        assert!(invalid(|b| b[0] = b'Y'));
        assert!(invalid(|b| b[4] = 2));
        assert!(invalid(|b| b[18] = 8));
        // rule values without statuses
        assert!(invalid(|b| b[18] = 4));
        assert!(invalid(|b| *b.last_mut().unwrap() = 2));
        // a section that the header flags announce is missing
        assert!(invalid(|b| b[18] = 1));
        assert!(invalid(|b| b[18] = 2));
        assert!(invalid(|b| b[18] = 3));
    }

    #[test]
    fn test_table_invalid_sections() {
        // an input, an output, its tolerance, and its scale; a computed and a legacy output
        let flags = Table::STATUS | Table::SCALES;
        let valid = |row0: [f64; 4], status0: u8| {
            let rows: [(&[f64], u8, &[u8]); 2] =
                [(&row0, 0, &[status0]), (&[3.0, 4.0, f64::INFINITY, 0.0], 0, &[0])];
            Table::parse(&file([1, 1, 1], flags, &rows)).is_ok()
        };
        assert!(valid([1.0, 2.0, 1e-15, 0.0], 1));
        assert!(valid([1.0, 2.0, 0.0, 5.0], 2));
        // a gap without the rule values, or an unknown status
        assert!(!valid([1.0, 2.0, 1e-15, 0.0], 3));
        assert!(!valid([1.0, 2.0, 1e-15, 0.0], 4));
        // a scale that is negative, infinite, or NaN, or that a legacy output has
        assert!(!valid([1.0, 2.0, 1e-15, -1.0], 1));
        assert!(!valid([1.0, 2.0, 1e-15, f64::INFINITY], 1));
        assert!(!valid([1.0, 2.0, 1e-15, f64::NAN], 1));
        assert!(!valid([1.0, 2.0, 1e-15, 5.0], 0));
        // a tolerance of a computed output or a convention that is negative, infinite, or NaN
        assert!(!valid([1.0, 2.0, -1e-15, 0.0], 1));
        assert!(!valid([1.0, 2.0, f64::INFINITY, 0.0], 2));
        assert!(!valid([1.0, 2.0, f64::NAN, 0.0], 1));

        // truncated in the status bytes, or with one too many
        let mut bytes = file([1, 1, 1], flags, &[(&[1.0, 2.0, 0.0, 0.0], 0, &[1])]);
        assert!(Table::parse(&bytes).is_ok());
        bytes.push(1);
        assert!(Table::parse(&bytes).is_err());
        bytes.truncate(bytes.len() - 2);
        assert!(Table::parse(&bytes).is_err());
    }

    #[test]
    fn test_metric_vectors() {
        // shared with `tools/tables/generate.py`
        let number = |s: &str| s.parse::<f64>().unwrap();
        for line in include_str!("../metric_vectors.tsv").lines() {
            if line.starts_with('#') {
                continue;
            }
            let fields = line.split('\t').collect::<Vec<_>>();
            let [actual, expected] =
                [0, 1].map(|i| fields[i].split(',').map(number).collect::<Vec<_>>());
            let scale = number(fields[2]);
            let error = if actual.len() == 2 {
                table_error(c64(actual[0], actual[1]), c64(expected[0], expected[1]), scale)
            } else {
                table_error(actual[0], expected[0], scale)
            };
            assert_eq!(error, number(fields[3]), "{line}");
        }
    }

    #[test]
    fn test_class() {
        let check = |status| Check {
            tol: 0.0,
            scale: 0.0,
            status,
        };
        let (inf, max) = (f64::INFINITY, f64::MAX);
        for status in [Status::Computed, Status::Convention] {
            assert!(passes("f", &[inf], check(status), inf));
            assert!(passes("f", &[0.0], check(status), 0.0));
            assert!(passes("f", &[f64::NAN], check(status), -f64::NAN));
            assert!(!passes("f", &[inf], check(status), -inf));
            assert!(!passes("f", &[f64::NAN], check(status), 1.0));
            // the error can't tell `f64::MAX` from +inf
            assert!(!passes("f", &[inf], check(status), max));
            assert!(!passes("f", &[1.0, -inf], check(status), c64(1.0, -max)));
            // nor -0 from +0, which only a convention checks
            let convention = status == Status::Convention;
            assert_eq!(passes("f", &[0.0], check(status), -0.0), !convention);
            assert_eq!(passes("f", &[-0.0], check(status), 0.0), !convention);
            assert_eq!(passes("f", &[inf, 0.0], check(status), c64(inf, -0.0)), !convention);
        }
        // a legacy output only has its error
        assert!(passes("f", &[inf], check(Status::Legacy), max));
        // a finite convention has its tolerance
        let convention = Check {
            tol: 1e-15,
            scale: 0.0,
            status: Status::Convention,
        };
        assert!(passes("f", &[1.0], convention, 1.0 + 2e-15));
        assert!(!passes("f", &[1.0], convention, 1.0 + 8e-15));
        assert!(!passes("f", &[1.0], convention, 0.0));
    }

    #[test]
    fn test_gap() {
        let flags = Table::STATUS | Table::SCALES | Table::RULES;
        let (tol, status) = (1e-15, Status::Gap as u8);
        // a gap with the reference 2 and the rule value `rule`, and the actual output `actual`
        let run = |reference: f64, rule: f64, scale: f64, actual: f64| {
            let row = [1.0, reference, tol, scale, rule];
            let table = file([1, 1, 1], flags, &[(&row, 0, &[status])]);
            check("f", &Table::parse(&table).unwrap().test_cases::<f64>(), |_| actual)
        };
        let nan = f64::NAN;
        // the gap is open if the output is the rule's value
        assert_eq!(run(2.0, nan, 0.0, nan), Ok(1));
        assert_eq!(run(2.0, 0.0, 0.0, 0.0), Ok(1));
        // and closed if it is the reference
        assert!(
            run(2.0, nan, 0.0, 2.0)
                .unwrap_err()
                .contains("gap closed at row 0")
        );
        // a zero against a nonzero reference is a class mismatch, however small the reference
        assert!(
            run(5e-324, nan, f64::MIN_POSITIVE, 5e-324)
                .unwrap_err()
                .contains("gap closed")
        );
        // anything else fails, even if it is near neither
        for actual in [3.0, 2.0 + 1e-10, f64::INFINITY, 0.0] {
            assert!(
                run(2.0, nan, 0.0, actual)
                    .unwrap_err()
                    .contains("1/1 tests failed")
            );
        }
        assert!(run(2.0, 0.0, 0.0, -0.0).is_err());
        assert!(run(2.0, 0.0, 0.0, 1e-300).is_err());
        // a finite rule value is checked even where its partner is NaN, and is the desired one
        let run2 = |actual: (f64, f64)| {
            let row = [1.0, 2.0, 3.0, tol, 0.0, nan, 1e-300];
            let table = file([1, 2, 1], flags, &[(&row, 0, &[status])]);
            check("f", &Table::parse(&table).unwrap().test_cases::<Complex<f64>>(), |_| {
                c64(actual.0, actual.1)
            })
        };
        assert_eq!(run2((nan, 1e-300)), Ok(1));
        assert!(run2((nan, 1e-16)).is_err());
        assert!(run(2.0, 1.0, 0.0, 3.0).unwrap_err().contains("desired=1"));
    }

    #[test]
    fn test_scale() {
        // near a zero, where the error is relative to the scale
        let check = |scale| Check {
            tol: 1e-15,
            scale,
            status: Status::Computed,
        };
        let (expected, actual) = (1e-3, 1e-3 + 1e-15);
        assert!(!passes("f", &[expected], check(0.0), actual));
        assert!(passes("f", &[expected], check(1.0), actual));
        assert!(!passes("f", &[expected], check(1.0), actual + 1e-14));
        // a scale below the reference changes nothing
        assert!(!passes("f", &[expected], check(1e-6), actual));
        assert!(!passes("f", &[expected], check(1.0), f64::NAN));
    }

    #[test]
    fn test_rtol_min() {
        // the input `x`, and two outputs with tolerances of 0 and the statuses `status`
        let cases = |x: f64, status: [u8; 2]| {
            let row = [x, 1.0, 1.0, 0.0, 0.0];
            let table = file([1, 2, 2], Table::STATUS, &[(&row, 0, &status)]);
            Table::parse(&table).unwrap().test_cases::<(f64, f64)>()
        };
        // the rule for xsref's `msm2` at an even m only applies to its legacy outputs
        let actual = |_: &[f64]| (1.0, 1.0 + 1e-13);
        assert!(check("msm2", &cases(2.0, [0, 0]), actual).is_ok());
        assert!(check("msm2", &cases(2.0, [1, 0]), actual).is_ok());
        assert!(check("msm2", &cases(2.0, [0, 1]), actual).is_err());
        assert!(check("msm2", &cases(1.0, [0, 0]), actual).is_err());
        assert!(check("f", &cases(2.0, [0, 0]), actual).is_err());
        // the rule for the ill-conditioned `cyl_bessel_i` at v < -100 applies to any output
        let actual = |_: &[f64]| (1.0 + 5e-13, 1.0 + 5e-13);
        assert!(check("cyl_bessel_i", &cases(-150.5, [0, 0]), actual).is_ok());
        assert!(check("cyl_bessel_i", &cases(-150.5, [1, 2]), actual).is_ok());
        assert!(check("cyl_bessel_i", &cases(1.0, [1, 2]), actual).is_err());
    }

    #[test]
    fn test_complex_parts() {
        // a complex output is one logical output
        let check = Check {
            tol: 0.0,
            scale: 0.0,
            status: Status::Convention,
        };
        let nan = Complex::new(f64::NAN, f64::NAN);
        assert!(passes("f", &[f64::NAN, f64::NAN], check, nan));
        assert!(!passes("f", &[f64::NAN, f64::NAN], check, c64(f64::NAN, 0.0)));
    }
}
