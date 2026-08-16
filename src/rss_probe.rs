use std::sync::OnceLock;

static RSS_PROBE_ENABLED: OnceLock<bool> = OnceLock::new();

pub(crate) fn enabled() -> bool {
    *RSS_PROBE_ENABLED.get_or_init(|| std::env::var_os("SKESA_RS_RSS_PROBE").is_some())
}

pub(crate) fn log(label: &str) {
    if !enabled() {
        return;
    }
    let current = current_rss_kb()
        .map(|kb| kb.to_string())
        .unwrap_or_else(|| "unknown".to_string());
    let peak = peak_rss_kb()
        .map(|kb| kb.to_string())
        .unwrap_or_else(|| "unknown".to_string());
    eprintln!("rss_probe\t{label}\t{current}\thwm={peak}");
}

pub(crate) fn log_values(label: &str, values: &[(&str, usize)]) {
    if !enabled() {
        return;
    }
    eprint!("rss_probe_values\t{label}");
    for (key, value) in values {
        eprint!("\t{key}={value}");
    }
    eprintln!();
}

fn current_rss_kb() -> Option<usize> {
    status_kb("VmRSS:")
}

fn peak_rss_kb() -> Option<usize> {
    status_kb("VmHWM:")
}

fn status_kb(prefix: &str) -> Option<usize> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        let Some(rest) = line.strip_prefix(prefix) else {
            continue;
        };
        return rest
            .split_whitespace()
            .next()
            .and_then(|value| value.parse().ok());
    }
    None
}
