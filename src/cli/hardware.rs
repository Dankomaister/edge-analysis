//! Best-effort system information for the startup banner.
use sysinfo::{CpuRefreshKind, MemoryRefreshKind, System};

fn socket_count() -> usize {
    // sysinfo lists logical CPUs but does not expose their package IDs.
    #[cfg(target_os = "linux")]
    if let Ok(info) = std::fs::read_to_string("/proc/cpuinfo") {
        return info
            .lines()
            .filter_map(|line| line.strip_prefix("physical id")?.split_once(':'))
            .map(|(_, id)| id.trim())
            .collect::<std::collections::HashSet<_>>()
            .len();
    }
    0
}

fn cpu_name(brand: &str, sockets: usize) -> String {
    let name = brand
        .replace("(R)", "")
        .replace("(TM)", "")
        .replace(" CPU @", " @")
        .replace("GHz", " GHz")
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ");
    if name.is_empty() {
        "Unknown".into()
    } else if sockets > 1 {
        format!("{sockets} × {name}")
    } else {
        name
    }
}

pub(super) fn details() -> [(&'static str, String); 5] {
    let mut system = System::new();
    system.refresh_cpu_list(CpuRefreshKind::nothing());
    system.refresh_memory_specifics(MemoryRefreshKind::nothing().with_ram());

    let brand = system.cpus().first().map_or("", |cpu| cpu.brand());
    let count = |n: usize| match n {
        0 => "Unknown".into(),
        _ => n.to_string(),
    };
    let memory = match system.total_memory() {
        0 => "Unknown".into(),
        bytes => format!("{:.1} GiB", bytes as f64 / (1_u64 << 30) as f64),
    };
    [
        ("CPU", cpu_name(brand, socket_count())),
        ("Architecture", System::cpu_arch()),
        (
            "Physical cores",
            count(System::physical_core_count().unwrap_or(0)),
        ),
        ("Logical cores", count(system.cpus().len())),
        ("Memory", memory),
    ]
}

#[cfg(test)]
mod tests {
    use super::cpu_name;

    #[test]
    fn cpu_label_formats_multiple_sockets_and_handles_missing_data() {
        assert_eq!(
            cpu_name("Intel(R) Xeon(R) Gold 6240R CPU @ 2.40GHz", 2),
            "2 × Intel Xeon Gold 6240R @ 2.40 GHz"
        );
        assert_eq!(cpu_name("Apple M4", 1), "Apple M4");
        assert_eq!(cpu_name("", 0), "Unknown");
    }
}
