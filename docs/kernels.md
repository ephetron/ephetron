# Kernels

Ephetron reads JPL SPK kernels (`.bsp` files). They are not shipped with
the package.

## Downloading

`ephetron.download()` fetches DE440s (1849–2150, 32 MB) from JPL, checks
its size and pinned SHA-256, and stores it in a user cache directory. A
copy that is already there is reused if it still matches. `Ephemeris()`
with no arguments does the same on first use.

```pycon
>>> import ephetron
>>> path = ephetron.download()
>>> path.name
'de440s.bsp'
>>> sorted(ephetron.kernels.KNOWN_KERNELS)
['de440s.bsp']
```

The cache directory is `~/Library/Caches/ephetron` on macOS,
`%LOCALAPPDATA%\ephetron\Cache` on Windows and `~/.cache/ephetron`
elsewhere (`$XDG_CACHE_HOME` is honoured). Set `EPHETRON_DATA_DIR` to use
another directory, or pass `directory=` to `download`.

The download uses the operating system's certificate store (through
`truststore`), because JPL's certificate chain ends at a root that some
Python certificate bundles lack.

## Working offline

Any kernel file can be opened by path, without a network:

```pycon
>>> eph = ephetron.Ephemeris(path)
```

`Ephemeris` also accepts a list of kernels. Where several cover the same
body and time, the later one is used, so a satellite kernel or a
longer-span kernel can be layered over DE440s:
`Ephemeris(["de440s.bsp", "de440.bsp"])`, with paths for kernels the
library does not download itself. Kernels are read into memory once and
shared, so an `Ephemeris` is cheap to create and safe to use from several
threads.

## Looking inside a kernel

```pycon
>>> kernel = ephetron.SpkKernel(path)
>>> segments = kernel.segments()
>>> len(segments)
14
>>> moon = next(s for s in segments if s.target == 301)
>>> moon.center, moon.data_type
(3, 2)
>>> position, velocity = kernel.state(301, 3, 0.0)
>>> round(sum(x * x for x in position) ** 0.5)
397559
```

`state` gives one segment's position (km) and velocity (km/s) of a target
relative to its centre, at TDB seconds past J2000;
`Ephemeris.barycentric_state` chains segments to the solar-system
barycentre.

## Smaller kernels

A web or mobile app rarely needs all of DE440s. `ephetron.kernels.subset`
writes a kernel with fewer bodies and a shorter span:

```pycon
>>> from ephetron.kernels import subset
>>> import tempfile, pathlib
>>> out = pathlib.Path(tempfile.mkdtemp()) / "de440s-web.bsp"
>>> web = subset(
...     path,
...     out,
...     bodies=["sun", "moon", "mercury", "venus", "mars", "jupiter",
...             "saturn", "uranus", "neptune", "pluto"],
...     start=ephetron.Time.from_calendar(1899, 1, 1, scale="tdb"),
...     end=ephetron.Time.from_calendar(2101, 1, 1, scale="tdb"),
... )
>>> round(web.stat().st_size / 1e6, 1)
22.1
>>> small = ephetron.Ephemeris(web)
>>> t = small.time_scales.utc(2024, 3, 20, 3, 6)
>>> small.position("moon", t) == eph.position("moon", t)
True
```

The Chebyshev records are copied unchanged, so positions from a subset
are identical to those from the original wherever the subset has data;
outside its span it raises `KernelError`. A position needs the kernel a
little before its time (light-time: up to 5.5 hours for Pluto) and a
minute either side (for the speeds), so cut a subset with a margin: the
span 1899–2101 serves every date from 1900 to 2100. The Earth is always kept
(positions are geocentric), and so are the segments that chain each body
to the solar-system barycentre. Bodies can also be given as NAIF IDs.
`SpkKernel.subset(targets, start_et, end_et)` returns the bytes instead
of writing a file.

The same tool is a command-line program in the repository:

```sh
cargo run -p ephetron-kernel-tools --release -- \
    subset de440s.bsp de440s-web.bsp --start 1899 --end 2101
cargo run -p ephetron-kernel-tools --release -- info de440s-web.bsp
```

Sizes of DE440s subsets with the Sun, Moon, planets and Earth (the Moon is
about two thirds of each):

| Span | Size |
|------|------|
| 1849–2150 (all of DE440s) | 32.7 MB |
| 1899–2101 (recommended for the web: dates 1900–2100) | 22.1 MB |
| 1949–2051 (dates 1950–2050) | 11.2 MB |

The coefficients barely compress (gzip saves about 5 %, Brotli about
11 %).

Next: [Models and accuracy](accuracy.md).
