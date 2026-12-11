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

Next: [Models and accuracy](accuracy.md).
