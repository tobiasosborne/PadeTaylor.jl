#!/usr/bin/env python3
"""film/cues.json: every time at which something happens on the screen, for the page that draws and the score that sounds."""
import json, math, os
here = os.path.dirname(os.path.abspath(__file__))
data = lambda n: json.load(open(os.path.join(here, "data", n)))
solver, plane = data("solver.json"), data("plane.json")
run = next(r for r in solver["runs"] if r["start"] == 1.5 and r["rtol"] == 1e-5)
way = run["start"] - run["steps"][-1][0]
steps = [round(2 * (run["start"] - x) / way, 4) for x, *_ in run["steps"]]
r = lambda v: [round(x, 4) for x in v]
charts = plane["charts"]
cues = {
    "fps": 30, "seconds": 60, "beat": 2 / 3, "bar": 2,
    "cuts": [0, 2, 4, 6, 10, 14, 22, 26, 30, 36, 42, 46, 56, 60],
    "solver_steps": steps,                                    # one each accepted step, the last at 2.0
    "taylor_rings": r(4 + k / 12 for k in range(24)),         # orders 3, 6, … 72
    "chart_plates": r([6] + [6 + 2 / 3 + k / 3 for k in range(6)] + [6 + 8 / 3]),   # the disc, six tints, the red lines
    "first_charts": r(10 + k / 3 for k in range(12)),
    "flood": {"from": 14, "to": 22, "charts_from": 12, "charts_to": charts, "law": "exponential"},
    "poles": {"from": 22, "to": 24, "law": "linear"},         # the red plate: every pole, in the order of the atlas
    "turns": [36, 38, 40, 42],
    "branches": r(42 + k / 3 for k in range(7)),
    "generations": r(46 + 2 * k / 3 for k in range(5)),
    "rise": 50,                                               # the disc in relief
    "words": [[2, 4, "One pole."], [6, 10, "One chart."], [14, 18, "An atlas."], [22, 26, "95,627 poles."], [27.3333, 30, "Here, none."],
              [36, 38, "Go round once."], [38, 42, "Another answer."], [44, 46, "Seven at once."], [48.6667, 52, "177 sheets."], [56, 60, "PadeTaylor.jl"]],
}
json.dump(cues, open(os.path.join(here, "cues.json"), "w"), ensure_ascii=False, indent=1)
print("steps heard one by one before they are faster than 25 a second:", sum(1 for a, b in zip(steps, steps[1:]) if b - a > .04))
