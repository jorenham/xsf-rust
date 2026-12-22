default:
    @just --list

build *args:
    cargo build {{ args }}

test *args:
    cargo test {{ args }}

check *args:
    cargo check {{ args }}

clean *args:
    cargo clean {{ args }}

clippy *args:
    cargo clippy --all-targets --all-features {{ args }}

fmt *args:
    cargo fmt {{ args }}

[positional-arguments]
accuracy *args:
    uv run --project tools tools/accuracy/accuracy.py "$@"

[positional-arguments]
pfq-map *args:
    uv run --project tools tools/accuracy/pfq_map.py "$@"

[positional-arguments]
fuzz-diff *args:
    uv run --project tools tools/accuracy/fuzz_diff.py "$@"

[positional-arguments]
domain-diff *args:
    uv run --project tools tools/accuracy/domain_diff.py "$@"

[positional-arguments]
stale-rows *args:
    uv run --project tools tools/accuracy/stale_rows.py "$@"

[positional-arguments]
bias *args:
    uv run --project tools tools/accuracy/bias.py "$@"

[positional-arguments]
bench *args:
    uv run --project tools tools/accuracy/bench.py "$@"

[positional-arguments]
diff-coverage *args:
    uv run --project tools tools/lints/diff_coverage.py "$@"

[positional-arguments]
fails-on-base *args:
    uv run --project tools tools/lints/fails_on_base.py "$@"

[positional-arguments]
libm-wobble *args:
    uv run --project tools tools/lints/libm_wobble.py "$@"

[working-directory("tools")]
lint-py:
    uv run ruff check
    uv run ruff format --check
    uv run pyrefly check
    uv run pyrefly coverage check --extend-project-excludes stubs

doc *args:
    RUSTDOCFLAGS="--html-in-header katex.html --cfg docsrs" cargo +nightly doc --all-features --no-deps -Zrustdoc-map {{ args }}

# check that the math of every rustdoc page renders, after `just doc`
doc-math:
    npm ci --prefix tools/katex --ignore-scripts --no-audit --no-fund
    node tools/katex/check.js katex.html target/doc/xsf
