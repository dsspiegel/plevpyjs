# PlEvPyJS

[Open the planet cooling lab](https://dsspiegel.github.io/plevpyjs/) · [Evolution](https://dsspiegel.github.io/plevpyjs/#evolution) · [Live JavaScript solver](https://dsspiegel.github.io/plevpyjs/#live)

How does starlight change the escape of a giant planet’s internal heat? Explore the same synthetic atmospheres in Python and JavaScript. The site runs without a server. Download the repository and open `index.html` with the adjacent `web/` directory in place.

## Two experiments

* In **Cooling lab**, compare 128 K and 130 K at k = 0.10. Probe the radiative gap, then try the boundary puzzle to see how an apparently good match can fail elsewhere in the column.
* In **Evolution**, compare an isolated planet with two that receive starlight. One also gains a prescribed deep heat source. Move the switch from 1 to 3 Gyr and see whether contraction reverses.

Select **Flip to PlEvJS** in the upper left to carry the controls over to a live browser calculation. PlEvPy displays the saved Python runs. Each side exports its own CSV. Repeated optical depths in a profile are one-sided samples at an interface.

The grey atmosphere and n = 1 polytropic interior are teaching models. Time is measured from a chosen initial radius. These trajectories cannot date a real planet. See [assumptions and tolerances](tests-plan.md).

## Run the calculations

From the repository root with Python 3.9 or later and a recent Node.js, use a virtual environment. The commands below use a POSIX shell.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -e .
python3 -m plevpy
python3 -m unittest discover -s tests -p test_science.py
python3 build_lab.py
python3 build_tracks.py
node tests/plevjs.cjs
node tests/thermal.cjs
```

[Atmospheric grid](build_lab.py) generates 273 columns plus three deliberately rejected profiles. [Cooling histories](build_tracks.py) uses the k = 0.10 slice to evolve 39 trajectories. Run the generators in that order. No external data or unpublished equation-of-state tables are required.

The [Python atmosphere](plevpy/atm.py) uses special functions and the [JavaScript atmosphere](web/plevjs.js) integrates the streams numerically. [Python evolution](plevpy/thermal.py) uses DOP853 for radius. [Browser evolution](web/thermal.js) uses RK4 for inverse radius. The two implementations test consistency within the shared physical assumptions. Both evolution solvers interpolate a flux table with 2 K spacing. Near 129 K, where the detached layer first appears, this can overstate the displayed luminosity by up to 1.7%. The effect on radius is below 0.00003 Jupiter radii.

Reference outputs include the [atmosphere solve log](validation/lab.json), [atmosphere comparison](validation/plevjs.txt), [evolution checks](validation/thermal.txt) and [evolution comparison](validation/thermal-js.txt). JavaScript tests use Node's built-in modules. The decorative [planet illustration](web/planet.cjs) is already included. Only regenerating the illustration requires @napi-rs/canvas.

## Background and credits

Greg Novak and David S. Spiegel developed the original [PlEvPy](https://github.com/gnovak/plevpy). The two-stream formulation follows [Robinson & Catling (2012)](https://arxiv.org/abs/1209.1833). David Spiegel directed the revival and proposed the reversible interface. OpenAI Codex implemented the modern solvers, site and numerical comparisons. Claude Code checked the illustrative energy and boundary equations. Antigravity tested atmospheric examples with alternative numerical discretizations. AI-assisted checks do not establish physical validity.

## Cite and reuse

If you use PlEvPyJS in research, teaching or other published work, please cite it:

> Spiegel, D. S., & Novak, G. (2026). *PlEvPyJS* (version 0.2.0.dev0). https://github.com/dsspiegel/plevpyjs

[CITATION.cff](CITATION.cff) has the same details in machine-readable form. The code is available under the [MIT License](LICENSE).
