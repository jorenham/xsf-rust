#[test]
fn test_softplus_f64() {
    let x = [-100.0, -1.0, 0.0, 1.0, 100.0];
    let y = x.map(|xi: f64| xi.exp().ln_1p());
    xsref::assert_close_atol(x.map(xsf::softplus), y, 0.0, 1e-15, x);
}
