use std::sync::OnceLock;

static RSS_PROBE_ENABLED: OnceLock<bool> = OnceLock::new();

pub fn log(label: &str) {
    if !*RSS_PROBE_ENABLED.get_or_init(|| std::env::var_os("SKESA_RS_RSS_PROBE").is_some()) {
        return;
    }
    if let Some(kb) = current_rss_kb() {
        eprintln!("rss_probe\t{label}\t{kb}");
    } else {
        eprintln!("rss_probe\t{label}\tunknown");
    }
}

fn current_rss_kb() -> Option<usize> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        let Some(rest) = line.strip_prefix("VmRSS:") else {
            continue;
        };
        return rest
            .split_whitespace()
            .next()
            .and_then(|value| value.parse().ok());
    }
    None
}
