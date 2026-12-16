 ▐▛███▛█   Claude Code v2.1.348
▝▜██████▀  Opus 5.5 · Claude Pro
 ▝▝   ▝▝   ~/GitHub/acmaggs.github.io/teach


❯ proof read the teaching documents in this directory and below. There is a     
  mixture of html, python and jupyter notebooks                                 

⏺ I'll start by surveying what's in the directory.

  Ran 2 shell commands (ctrl+o to expand)

⏺ There are no .ipynb files here; the large HTML files look like notebooks
  exported by nbconvert. Let me check that and the .gz file.

  Searched for 1 pattern (ctrl+o to expand)

⏺ I'll write a small extractor that pulls just the markdown text and code inputs
  out of each exported notebook, so I can read the actual content without the
  260 KB of embedded CSS.

  Ran 1 shell command (ctrl+o to expand)

⏺ Small enough to read in full. Let me read the main notebooks.

  Ran 1 shell command (ctrl+o to expand)

⏺ The text says "python run.html" and "Classes should only be defined in .html
  files," which suggests a find-and-replace turned every .py into .html. I'm
  checking the raw HTML to confirm. · summary

  Ran 1 shell command (ctrl+o to expand)

⏺ The .html files are enscript listings of the .py sources, so those links are
  intentional, but the conversion broke the run instructions (e.g. "python
  run.html"), which I'll flag. Next I'm checking the remaining notebooks. 
  · summary

  Ran 2 shell commands (ctrl+o to expand)

⏺ The listings match the .py sources. Let me check that the starter code
  actually runs with a current matplotlib, and test the Subclassing example
  against the current simul.py.

⏺ Bash(python3 -c "import
      matplotlib,numpy;print(matplotlib.__version__,numpy.__version__)";
      MPLBACKEND=Agg python3 -c "
      from simul import Simul…)
  ⎿  3.11.2 2.5.5
     Animate OK
     positional OK
  ⎿  2 files changed (binary, mode only, too large, or hidden by a rule or 
     hook)
     __pycache__/simul.cpython-315.pyc
     __pycache__/animate.cpython-315.pyc

⏺ Starter code runs fine on matplotlib 3.11 / numpy 2.5, and the Subclassing
  example works because it passes arguments by position. Now the remaining
  notebooks.

  Ran 1 shell command (ctrl+o to expand)

⏺ A find-and-replace also turned matplotlib.pyplot into matplotlib.htmlplot, so
  I'm searching for every other place it happened. · summary

  Ran 1 shell command (ctrl+o to expand)

⏺ Now the project notebooks.

  Ran 1 shell command (ctrl+o to expand)

⏺ The physics checks out after I worked through the virial derivation and the
  unequal-mass collision formulas. The remaining problems are notation and
  typos, so I'm now checking the full Growing text and every relative link. 
  · summary

  Ran 1 shell command (ctrl+o to expand)

⏺ One broken internal link: Krauth_BC.pdf, which git shows was deleted in an
  earlier commit. Quick check that the external links still resolve:

  Ran 2 shell commands · 1 failed (ctrl+o to expand)

⏺ I read all 22 exported notebooks (markdown and code), the three .py files and
  their HTML listings, and checked every link. I didn't change any files. Two
  things to know first:

  - There are no .ipynb files in teach/. All the notebooks are HTML exports, so
    fixes need to go into your source notebooks and then be re-exported.
  - The physics checks out. I worked through the equal- and unequal-mass
    collision rules, the virial derivation (including the wall term −4L(L/2−σ)P
    and the final P(L−2σ)L formula) and the periodic time bound. The derivations
    are correct; the problems are notation, wording and consistency.

  1. Serious: these will stop students

  A find-and-replace of "py" → "html" damaged the text. run.html, simul.html and
  animate.html are listings of the .py files (I checked they match the sources
  exactly), so linking to them is fine. But the replacement also changed text
  that students type or run:
  - Start.html (and index.html, which points to it) tells students to type
    python run.html (twice). It also says "Classes should only be defined in
    .html files" and "rewrite the physics entirely in simul.html". These should
    all say .py.
  - The line import matplotlib.htmlplot as plt should be matplotlib.pyplot. It
    appears in all 7 cells of Hints.html and in Project/Distributions.html, so
    every one of those examples fails on import.
  - The empty files ClassExample/*py.html and Project/*py.html, with a literal *
    in the name, look like leftovers from the same script. Delete them.

  Broken link: Project/Conduction.html links to Krauth_BC.pdf, which git shows
  was deleted. The text sends students to "Algorithm 2.10" in that file.

  Wrong parameter names:
  - Subclassing.html uses sample_time, but simul.py uses simul_time. The example
    still runs only because the arguments are passed by position.
  - HowToSaveObjects.html says "move forwards sample_time".
  - Start.html says simul.time, and Project/Reverse.html says _simul_time.

  Starter code doesn't match the instructions:
  - Start.html says md_step() is called 200 times via animate.go(nframes=200),
    but run.py has nframes=75.
  - simul.py hard-codes particle positions up to 5. Several examples use L=4
    (Start, Hints, HowToSaveObjects), which puts particles outside the box. You
    can see this in the HowToSaveObjects output (x = 5.09).
  - Start.html says Animate works with any class that defines just position and
    md_step(). It also reads sigma and L.

  2. Inconsistencies a student will notice

  - σ is called both a radius and a diameter. run.py, simul.py and animate.py
    use the radius; Collisions.html says "if the particles have diameter σ".
  - "Hard spheres" appears where you mean hard disks: Gas, Dimers,
    VirialTheorem.
  - Hints intro says to subclass AnimateSimul and modify _anim_step(). The
    actual names are Animate and anim_step(). Similarly, Adiabatic says
    _wall_time(), which should be wall_time().
  - Start numbering: there are two sections numbered "3."
  - Mixing: the text says 5000 points, but the code uses size=4999.
  - Stadium: for chaotic separation, which grows exponentially, a semi-log plot
    is the natural choice, not log-log.
  - Pressure.html: "The time average of this quantity is LP" is only true for
    one wall. Over all four walls it is 4LP, and VirialTheorem uses 4LP.
  - VirialTheorem.html:
    - The left-hand side G = (1/t)∫Ġ dt should be ⟨Ġ⟩.
    - It says "the contribution to W", which should be G.
    - The wall term uses |vᵢ|, which should be the normal component.
    - Pair terms are missing dot products: r_i Δv_i.
    - "b … in the quadratic equation" clashes with van der Waals' b in Gas.html.
    - "From memory we require 1/d" can now be stated as a fact, since Σmv² =
      d·NkT.
  - Collisions.html: \hat{\bf r}.\cdot (twice) has an extra dot.
  - HowToSaveObjects: writer.writerow(simul.position) writes one row of array
    strings. You probably meant writerows.
  - Hints, "Changing box": the code uses the global simulation.L instead of
    self.simul.L.
  - Hints, "Different sizes": the code passes diameters as widths, while
    elsewhere it uses 2*sigma.
  - Stale output: "base construct" and "AnimateSimul" printouts no longer match
    the code.

  3. Spelling and grammar

  File: Start
  Current text → Suggested fix: "look and the simulation" → "look at"; "a
    explanation" → "an"; "manage in interactions" → "manage interactions";
    "bounce correctly of" → "off"; "is is normal" → "it is"; "The can be
    approached" → "They"; "Moving Wall.`" (stray backtick); "Any (non-visual)
    code producing the pressure time series." is not a full sentence
  ────────────────────────────────────────
  File: point2d
  Current text → Suggested fix: "multiple the position" → "multiply"
  ────────────────────────────────────────
  File: simul.py docstring
  Current text → Suggested fix: "moves the particles with at velocity" → "at
    constant velocity"
  ────────────────────────────────────────
  File: Collisions
  Current text → Suggested fix: "two function" → "functions"; "print and
    error" → "an error"
  ────────────────────────────────────────
  File: Subclassing
  Current text → Suggested fix: "interests of using classes it the" → "is
    the"; the comment # m number of iterations is stale
  ────────────────────────────────────────
  File: HowToSaveObjects
  Current text → Suggested fix: "without have to have" → "without having to";
    truncated comment # we
  ────────────────────────────────────────
  File: Water
  Current text → Suggested fix: "Here mixture" → "Here a mixture"; "evolution
    of time scales" → "on"; French left in: "stages industriels", "TP Thermo"
  ────────────────────────────────────────
  File: Adiabatic
  Current text → Suggested fix: Title "Adibatic" → "Adiabatic"; "walls moves"
    → "move"; "In a second time" → "Then"
  ────────────────────────────────────────
  File: Attraction
  Current text → Suggested fix: "collisions rules" → "collision rules";
    "trickly" → "tricky"
  ────────────────────────────────────────
  File: Conduction
  Current text → Suggested fix: "This project is difficult talk with us first
    if you attempt" → "…is difficult; talk to us first if you attempt it"
  ────────────────────────────────────────
  File: Dimers
  Current text → Suggested fix: "Either:" is followed by unbulleted options;
    empty trailing cell
  ────────────────────────────────────────
  File: Distributions
  Current text → Suggested fix: "compare their distributions. the
    KS-statistic" → "The"; "is this the same as in 1 ?" → "…as in question 1?"
  ────────────────────────────────────────
  File: Gas
  Current text → Suggested fix: "Claussius" → "Clausius"; "when then dynamics"
    → "the dynamics"; "extract a value for … b." should end in "?"
  ────────────────────────────────────────
  File: VirialTheorem
  Current text → Suggested fix: "Claussius"; "Thus the average … is thus zero"
    (double "thus")
  ────────────────────────────────────────
  File: Periodic
  Current text → Suggested fix: "to to bound"
  ────────────────────────────────────────
  File: Mixing
  Current text → Suggested fix: "Talk with a member of staff how this works" →
    "…about how this works"
  ────────────────────────────────────────
  File: Reverse
  Current text → Suggested fix: Unclosed quote in "billiard table; "perfect
    reversible" → "perfectly"; "as a function of the time delay." → "?";
    "inverse the speeds" → "reverse the velocities"
  ────────────────────────────────────────
  File: Stadium
  Current text → Suggested fix: "proove" → "prove"; "s little subtle" → "a
    little"; "every time it moves its radius" → "…moves a distance equal to
    its radius"
  ────────────────────────────────────────
  File: Radial
  Current text → Suggested fix: Trailing period in the heading

  4. Housekeeping

  - Untitled.html is an empty notebook that is published on the site.
  - The video https://turner.pct.espci.fr/~amaggs/Water.webm didn't respond from
    here; it may only be reachable on the ESPCI network. The other external
    links all work.
  - The cells in Hints, Collisions and Mixing were run out of order (In [12], In
    [9], In [6]…). A clean "Restart & Run All" before exporting would fix that
    and refresh the stale outputs.
  - The starter code runs fine on matplotlib 3.11 and numpy 2.5. animate.py has
    an unused from simul import Simul.

  If you can point me to the source .ipynb files, I can apply these fixes there.
  I could also fix Start.html and Hints.html directly, but those fixes would be
  lost the next time you export.

✻ Worked for 2m 34s · done 12:32 PM