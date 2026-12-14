# Avalanche runout near Dhundi, Solang Valley

I wanted to see how far an avalanche on a real Himalayan slope would travel, and how much that answer changes depending on which model and friction values you use. I took an elevation profile of a slope above Solang near Dhundi (Manali, India) and ran two runout models on it: the empirical alpha-beta method and a Voellmy-Salm sliding block.

![Profile and runout](figures/fig1_profile_runout.png)
*Figure 1: Slope profile and modelled runout. Plotted in Python using code written with AI assistance.*

## The slope

The profile is a straight line along 32.355°N, from a crest at about 3,890 m (77.164°E) west down to Solang Nala (~2,850 m). I used SRTM 30 m elevation data from the Open Topo Data API, sampled at 100 points about 49 m apart. The data is in `data/profile_dhundi_srtm30m.csv`.

Going downhill, the slope has a long 20-26° upper face, a steeper 29-35° section (which is treated as the release zone), a short bench, a very steep 45-48° drop, and then a hollow at about 2,995 m. After the hollow there's a small spur (~3,120 m) and then the river.

## Models

**Alpha-beta (Lied & Bakkehøi, 1980).** This is a statistical method based on Norwegian avalanche records. You measure β, the angle from the top of the release zone to the point where the slope first drops below 10°. The runout angle is then α = 0.96β − 1.4° (standard deviation about 2.3°), and the avalanche stops where a line at angle α from the release point meets the ground.

**Voellmy-Salm sliding block.** This treats the avalanche as one block sliding down the slope with two kinds of friction:

$$\frac{dv}{dt} = g\sin\theta - \mu g\cos\theta - \frac{g v^2}{\xi h}$$

μ is dry friction and ξ is a drag term that grows with speed. h is the flow height (I used 1 m, and 2 m for comparison).

If you write this in terms of u = v² and distance along the slope, it becomes du/ds = A − Bu. The slope angle is constant on each segment of the profile, so this can be solved exactly on each segment. That way the code doesn't need any time steps. The block starts at rest at the top of the release zone and stops when u hits zero.

To check the code, I ran it with no drag on a made-up slope. In that case the stopping point can be worked out by hand from energy conservation, and the model matched it to within 0.01 m (`tests/test_models.py`).

## Results

| Run | Runout from crest (m) | Where it stops |
|---|---|---|
| Alpha-beta (β = 33.5°, α = 30.8°) | 2,046 (1,987-2,089) | hollow |
| Voellmy, μ = 0.30, ξ = 1000 | 2,009 | hollow, max 23 m/s |
| Voellmy, μ = 0.20, ξ = 1000 | 2,027 | hollow, max 24 m/s |
| Voellmy, μ = 0.15, ξ = 2000 | 2,065 | hollow, max 34 m/s |
| Voellmy, μ = 0.20, ξ = 1000, raw DEM | 1,656 | 14 m bump on the bench |

I ran the Voellmy model for every combination of μ = 0.10-0.45 and ξ = 200-4000 m/s², with h = 1 and 2 m, on both the raw and the smoothed profile.

![Runout heatmap](figures/fig2_runout_heatmap.png)
*Figure 2: Runout for every μ and ξ combination. Plotted in Python using code written with AI assistance.*

Things I noticed:

- The two models agree. On the smoothed profile, every Voellmy run with μ ≤ 0.30 stopped in the hollow, between 1,978 and 2,203 m, which is where alpha-beta puts it too. None of the runs made it over the spur to the river.
- ξ mattered more than μ. Changing μ from 0.10 to 0.30 moved the runout by about 35 m on average. Changing ξ from 200 to 4000 moved it by about 112 m. I think this is because the steep part is short, so the avalanche never reaches its top speed, and the uphill side of the hollow stops it either way. μ only starts to matter above about 0.35, where the block gets stuck on the bench at around 1,600 m.
- The raw data has a 14 m bump on the bench at about 1,650 m. It's probably an SRTM error, since these are common in steep terrain. On the raw profile, 87 of 135 runs stopped at that bump, about 350 m short, because the block didn't have enough speed to get over it. After smoothing over about 150 m the bump goes away. So a single bad pixel changed the result more than the friction values did.
- Flow height changes things too. Going from h = 0.5 m to 3 m (μ = 0.2, ξ = 1000) raised the max speed from 17 to 39 m/s and the runout from 2,003 to 2,081 m. Since ξ and h only appear together as ξh, choosing h is basically choosing ξ.

![Runout vs xi](figures/fig3_runout_vs_xi.png)
*Figure 3: Runout vs ξ, raw vs smoothed profile. Plotted in Python using code written with AI assistance.*

![Speed along the path](figures/fig4_velocity.png)
*Figure 4: Avalanche speed along the path. Plotted in Python using code written with AI assistance.*

## Limitations

- The profile is a straight east-west line. I haven't checked that it follows the actual fall line or a known avalanche path, and real avalanches spread out and get channelled by gullies.
- A sliding block is very simplified. There's no spreading, no snow being picked up, no curvature effect, and no change in depth. Models like RAMMS solve the Voellmy equations in 2D over real terrain.
- I didn't calibrate μ, ξ or h. I just swept over typical ranges. The alpha-beta formula is fitted to Norwegian data and may not suit Himalayan slopes.
- I haven't compared any of this with a real recorded avalanche.
- SRTM is 30 m at best and has errors in steep, shadowed terrain. The amount of smoothing (3 points) was my own choice.

## Next steps

- Find real flow paths from a full DEM tile instead of using a straight line, and compare SRTM with Copernicus and ALOS data.
- Add the curvature term and some simple entrainment.
- Calibrate μ and ξ against recorded Himalayan avalanches.
- Try a 1D depth-averaged model along the path instead of a single block.

## Running it

```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python3 tests/test_models.py
python3 src/run_analysis.py
```

Figures go in `figures/` and the full sweep in `results/results.csv`.

## References

- Lied, K. & Bakkehøi, S. (1980). Empirical calculations of snow-avalanche run-out distance based on topographic parameters. *Journal of Glaciology*, 26(94).
- Voellmy, A. (1955). Über die Zerstörungskraft von Lawinen. *Schweizerische Bauzeitung*, 73.
- Salm, B., Burkard, A. & Gubler, H. (1990). Berechnung von Fliesslawinen. *Mitteilungen des Eidg. Instituts für Schnee- und Lawinenforschung*, 47.
- Perla, R., Cheng, T. T. & McClung, D. M. (1980). A two-parameter model of snow-avalanche motion. *Journal of Glaciology*, 26(94).
- Christen, M., Kowalski, J. & Bartelt, P. (2010). RAMMS: Numerical simulation of dense snow avalanches in three-dimensional terrain. *Cold Regions Science and Technology*, 63.
- Farr, T. G. et al. (2007). The Shuttle Radar Topography Mission. *Reviews of Geophysics*, 45.