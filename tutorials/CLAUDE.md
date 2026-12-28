# For Claude: the celFoam tutorials

Read [LESSONS.md](LESSONS.md) before you set up, change or judge a case. It holds what we
learned while building the solver: which case to start from, what each group of settings does,
how to compare with theory, which symptom has which cause, and what is still wrong.

Then read the README of the tutorial you start from. Its section "What this case teaches" says
why it is set up that way, and every entry of its input files has a comment.

Rules that saved us the most time:

1. Copy a tutorial or use `celfoam setup`. Do not start from an empty folder.
2. Check the mesh (`celCheck CASE`) and the state at rest before a long run. Coarse mesh first.
3. Take a whole set of flow rules, not single lines of it.
4. Compare with a formula (Janssen, Walters, Beverloo, Ergun), and average over stress waves.
5. Keep the comments: when you change a value, change its comment too. In the repository
   `tools/check_tutorial_comments.py` lists every entry without one.
