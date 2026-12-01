# [Interpolated Solar Position](@id interpolated-position)

The sun's geocentric coordinates change smoothly on annual and monthly timescales, so
[`Interpolated`](@ref SolarPosition.Positioning.Interpolated) samples them on a uniform grid and fits cubic B-splines.

Construction requires [Interpolations.jl](https://github.com/JuliaMath/Interpolations.jl),
which is a weak dependency, so load it first:

```@example interp
using SolarPosition
using Dates
using Interpolations

alg = Interpolated(SPA(); tspan = (DateTime(2024, 1, 1), DateTime(2025, 1, 1)))
```

The result is a drop in replacement for any other algorithm:

```@example interp
obs = Observer(52.35888, 4.88185; altitude = 100.0)
dt = DateTime(2024, 6, 21, 12, 30)

solar_position(obs, dt, alg)
```

## Accuracy

The interpolant can reproduce the wrapped algorithm to well below its own inherent 
accuracy.

```@example interp
times = collect(DateTime(2024, 6, 21):Minute(1):DateTime(2024, 6, 22))
exact = solar_position(obs, times, SPA(), NoRefraction())
fast = solar_position(obs, times, alg, NoRefraction())

maximum(abs.(fast.elevation .- exact.elevation))
```

## Speed

Construction samples `SPA` once per `step`, which defaults to one hour. Each query then
costs a few spline evaluations:

```@example interp
using BenchmarkTools

@btime solar_position($obs, $dt, $(SPA()), $(NoRefraction()));
@btime solar_position($obs, $dt, $alg, $(NoRefraction()));
nothing # hide
```

On the machine that built these docs this is roughly a 10x speedup per query, so the
construction cost is repaid after a few thousand queries. Below that, direct `SPA` is
the better tool. Two properties make the interpolant useful beyond raw speedup:

- It is observer independent. The splines capture the sun as seen from the Earth's
  center, so the same interpolant can be used for every location.
- It is immutable, so evaluation is thread safe by construction and composes with the
  [OhMyThreads extension](@ref parallel-computing).

## Rate of change

Because evaluation of the interpolant is cheap, derivatives come almost for free.
[`solar_rate`](@ref SolarPosition.Positioning.solar_rate) returns the rate of change
of azimuth and elevation in degrees per hour.

```@example interp
solar_rate(obs, dt, alg)
```

This can for example be useful to simulate tracker control loops.

## Out of range queries

Queries outside `tspan` throw by default, to prevent silent fallback to the slower exact 
algorithm:

```@example interp
try
    solar_position(obs, DateTime(2026, 1, 1), alg)
catch err
    println(err.msg)
end
```

Pass `out_of_range = :fallback` to get the wrapped algorithm outside the span
instead. 

```@example interp
alg_fb = Interpolated(
    SPA();
    tspan = (DateTime(2024, 1, 1), DateTime(2025, 1, 1)),
    out_of_range = :fallback,
)
solar_position(obs, DateTime(2026, 1, 1), alg_fb).elevation
```

This is convenient when you don't want to risk failing a
whole pipeline.
