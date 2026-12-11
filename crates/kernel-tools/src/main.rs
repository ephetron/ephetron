//! `ephetron-kernel`: list the segments of a JPL SPK kernel, or write a
//! subset of it with fewer bodies and a shorter time span.

use std::fmt::Write as _;
use std::process::ExitCode;

use ephetron::time::{Calendar, CalendarDate, JulianDate};
use ephetron::{Body, PlanetCenter, Spk};

const USAGE: &str = "\
Usage:
  ephetron-kernel info KERNEL
  ephetron-kernel subset INPUT OUTPUT [--bodies LIST] [--start DATE] [--end DATE]

subset writes a kernel holding only the bodies and dates asked for. The
Chebyshev records are copied unchanged, so positions from the subset are
identical to those from INPUT wherever the subset has data.

  --bodies LIST  comma-separated body names (sun, moon, mercury, venus,
                 mars, jupiter, saturn, uranus, neptune, pluto, earth) or
                 NAIF IDs. Default: every body in INPUT. The Earth is always
                 kept (positions are geocentric), and so are the segments
                 that chain each body to the solar-system barycentre.
  --start DATE   first date kept, YYYY or YYYY-MM-DD at 0h TDB (mixed
                 Julian/Gregorian calendar). Default: the start of INPUT.
  --end DATE     last date kept, the same form. Default: the end of INPUT.

A position needs the kernel up to a few hours before its time (light-time)
and a minute after (speeds), so leave a margin. Example: DE440s for every
date from 1900 to 2100 (22.1 MB):
  ephetron-kernel subset de440s.bsp de440s-web.bsp --start 1899 --end 2101
";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(out) => {
            print!("{out}");
            ExitCode::SUCCESS
        }
        Err(msg) => {
            eprintln!("ephetron-kernel: {msg}");
            ExitCode::FAILURE
        }
    }
}

fn run(args: &[String]) -> Result<String, String> {
    match args.first().map(String::as_str) {
        Some("info") => match &args[1..] {
            [path] => info(path),
            _ => Err(format!("info takes one kernel path\n\n{USAGE}")),
        },
        Some("subset") => subset(&args[1..]),
        Some("-h" | "--help" | "help") => Ok(USAGE.to_owned()),
        _ => Err(format!("expected a command\n\n{USAGE}")),
    }
}

fn open(path: &str) -> Result<Spk, String> {
    Spk::open(path).map_err(|e| e.to_string())
}

fn info(path: &str) -> Result<String, String> {
    let spk = open(path)?;
    let mut out = format!("{path}: {} segments\n", spk.segments().len());
    let _ = writeln!(
        out,
        "{:>7} {:>7} {:>5} {:>12} {:>12}  name",
        "target", "center", "type", "start", "end"
    );
    for s in spk.segments() {
        let _ = writeln!(
            out,
            "{:>7} {:>7} {:>5} {:>12} {:>12}  {}",
            s.target(),
            s.center(),
            s.data_type(),
            date(s.start_et()),
            date(s.end_et()),
            s.name()
        );
    }
    Ok(out)
}

fn subset(args: &[String]) -> Result<String, String> {
    let mut paths = Vec::new();
    let mut bodies: Option<Vec<i32>> = None;
    let (mut start, mut end) = (f64::NEG_INFINITY, f64::INFINITY);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let mut value = |name: &str| {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{name} needs a value"))
        };
        match arg.as_str() {
            "--bodies" => bodies = Some(parse_bodies(&value("--bodies")?)?),
            "--start" => start = parse_date(&value("--start")?)?,
            "--end" => end = parse_date(&value("--end")?)?,
            a if a.starts_with('-') => return Err(format!("unknown option {a}\n\n{USAGE}")),
            a => paths.push(a.to_owned()),
        }
    }
    let [input, output] = &paths[..] else {
        return Err(format!("subset takes INPUT and OUTPUT paths\n\n{USAGE}"));
    };
    if let Some(b) = bodies.as_mut()
        && !b.contains(&399)
    {
        b.push(399);
    }
    let spk = open(input)?;
    let bytes = spk
        .subset(bodies.as_deref(), start, end)
        .map_err(|e| e.to_string())?;
    // Read it back before writing: the subset must be a valid kernel.
    let sub = Spk::from_bytes(bytes.clone()).map_err(|e| format!("internal error: {e}"))?;
    std::fs::write(output, &bytes).map_err(|e| format!("{output}: {e}"))?;
    let mut out = format!(
        "wrote {output}: {} segments, {:.1} MB\n",
        sub.segments().len(),
        mb(bytes.len())
    );
    if let Some(s) = sub.segments().first() {
        let _ = writeln!(
            out,
            "coverage: {} to {} (TDB)",
            date(s.start_et()),
            date(s.end_et())
        );
    }
    Ok(out)
}

#[allow(clippy::cast_precision_loss)]
fn mb(bytes: usize) -> f64 {
    bytes as f64 / 1e6
}

fn parse_bodies(list: &str) -> Result<Vec<i32>, String> {
    list.split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| {
            if let Ok(id) = s.parse::<i32>() {
                Ok(id)
            } else if s.eq_ignore_ascii_case("earth") {
                Ok(399)
            } else {
                Body::from_name(&s.to_ascii_lowercase())
                    .map(|b| b.naif_id(PlanetCenter::SystemBarycenter))
                    .map_err(|e| e.to_string())
            }
        })
        .collect()
}

/// `YYYY` or `YYYY-MM-DD` (a leading `-` for years before 1 BC) at 0h TDB,
/// as seconds past J2000.
fn parse_date(text: &str) -> Result<f64, String> {
    let bad = || format!("invalid date {text:?}; expected YYYY or YYYY-MM-DD");
    let (sign, rest) = match text.strip_prefix('-') {
        Some(r) => (-1, r),
        None => (1, text),
    };
    let parts: Vec<&str> = rest.split('-').collect();
    let (y, m, d) = match parts[..] {
        [y] => (y, "1", "1"),
        [y, m, d] => (y, m, d),
        _ => return Err(bad()),
    };
    let year = sign * y.parse::<i64>().map_err(|_| bad())?;
    let month = m.parse::<u8>().map_err(|_| bad())?;
    let day = d.parse::<u8>().map_err(|_| bad())?;
    let jd = Calendar::default()
        .to_julian_date(CalendarDate::new(year, month, day), 0.0)
        .map_err(|e| e.to_string())?;
    Ok(((jd.jd1() - 2_451_545.0) + jd.jd2()) * 86_400.0)
}

/// A TDB instant as `YYYY-MM-DD`, or the time in seconds if it is not a
/// whole day.
fn date(et: f64) -> String {
    let days = et / 86_400.0 + 2_451_545.0;
    let calendar = Calendar::default();
    match JulianDate::from_jd(days).and_then(|jd| calendar.from_julian_date(jd)) {
        Ok((d, s)) if s.abs() < 1e-3 => d.to_string(),
        Ok((d, s)) => format!("{d}+{s:.0}s"),
        Err(_) => format!("{et}s"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dates() {
        assert_eq!(parse_date("2000-01-01").unwrap(), -43_200.0);
        assert_eq!(
            parse_date("1900").unwrap(),
            parse_date("1900-01-01").unwrap()
        );
        assert!(parse_date("1900-13-01").is_err());
        assert!(parse_date("19o0").is_err());
        assert_eq!(date(-43_200.0), "2000-01-01");
    }

    #[test]
    fn bodies() {
        assert_eq!(
            parse_bodies("sun, Moon,mercury,mars,earth,499").unwrap(),
            [10, 301, 199, 4, 399, 499]
        );
        assert!(parse_bodies("vulcan").is_err());
    }

    #[test]
    fn usage() {
        assert!(run(&[]).is_err());
        assert!(run(&["help".into()]).unwrap().contains("subset"));
        assert!(run(&["subset".into(), "a".into()]).is_err());
    }
}
