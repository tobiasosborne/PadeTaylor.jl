#!/usr/bin/env python3
"""film/cues.json: every time at which something happens on the screen, for the page that draws and the score that sounds."""
import json, math, os
here = os.path.dirname(os.path.abspath(__file__))
data = lambda n: json.load(open(os.path.join(here, "data", n)))
solver, plane = data("solver.json"), data("plane.json")
run = next(r for r in solver["runs"] if r["start"] == 1.5 and r["rtol"] == 1e-5)
way = run["start"] - run["steps"][-1][0]
steps = [round(4 * (run["start"] - x) / way, 4) for x, *_ in run["steps"]]
r = lambda v: [round(x, 4) for x in v]
charts = plane["charts"]
cues = {
    "fps": 30, "seconds": 60, "beat": 2 / 3, "bar": 2,
    "cuts": [0, 4, 6, 10, 14, 18, 28, 30, 34, 40, 46, 50, 56, 60],
    "solver_steps": steps,                                    # one each accepted step, the last at 4.0
    "taylor_rings": r(6 + k / 6 for k in range(24)),          # orders 3, 6, … 72
    "chart_plates": r([10] + [10 + 2 / 3 + k / 3 for k in range(6)] + [10 + 8 / 3]),   # the disc, six tints, the red lines
    "first_charts": r(14 + k / 3 for k in range(12)),
    "flood": {"from": 18, "to": 28, "charts_from": 12, "charts_to": charts, "law": "exponential"},
    "turns": [40, 42, 44, 46],
    "branches": r(46 + k / 3 for k in range(7)),
    "generations": r(50 + 2 * k / 3 for k in range(5)),
    "rise": 54,                                               # the disc in relief
    "words": [[4, 6, "One pole."], [10, 14, "One chart."], [18, 24, "An atlas."], [28, 30, "95,627 poles."], [31, 34, "Here, none."],
              [40, 42, "Go round once."], [42, 46, "Another answer."], [52.6667, 56, "177 sheets."], [56, 60, "PadeTaylor.jl"]],
}
json.dump(cues, open(os.path.join(here, "cues.json"), "w"), ensure_ascii=False, indent=1)
print("steps heard one by one before they are faster than 25 a second:", sum(1 for a, b in zip(steps, steps[1:]) if b - a > .04))
