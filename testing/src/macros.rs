/// One `#[test] fn name() { xsref::test(func, sig, test_fn); }` per `name: func, sig, test_fn;`
#[macro_export]
macro_rules! tests {
    ($($name:ident: $func:literal, $sig:literal, $test_fn:expr;)*) => {
        $(
            #[test]
            fn $name() {
                $crate::test($func, $sig, $test_fn);
            }
        )*
    };
}
