# The film

One minute, vertical, for a phone. [SCRIPT.md](SCRIPT.md) is the drama, shot by shot. Every picture is read from an atlas.

    PT_CAP_THREADS=58 scripts/cap julia --project=. film/data.jl plane      # the tritronquée on 600 × 600, in order: 3 minutes, 290 MB
    scripts/cap julia --project=. film/data.jl pole                         # the solver that fails, the jet and the chart at 0
    PT_CAP_THREADS=40 scripts/cap julia --project=lib/Painleve web/export_surface.jl pvi_sheets      # 177 sheets of Painlevé VI: 15 minutes
    scripts/cap julia --project=lib/Painleve web/export_surface.jl piii_turns                        # and pvi_klein
    film/make final                                                         # frames, sound, film/build/padetaylor-final.mp4

| | |
|---|---|
| `cues.py`, `cues.json` | every time at which something happens, from the data, for the page and for the score |
| `film.html`, `film.js` | the page: `window.seek(t)` draws the picture at t seconds. `film.html?play` plays it, slowly |
| `score/` | the music: notes, samples, mix and measurements ([NOTES.md](score/NOTES.md), with the credits that go with the film) |
| `shot.sh`, `sheet.sh` | stills and contact sheets, for looking at while one works |

The data and the renders stay out of git.
