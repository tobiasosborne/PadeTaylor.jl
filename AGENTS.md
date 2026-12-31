# Founding principles

1. **Build the thing.** The package is the atlas of charts described in
   `DESIGN.md`. Progress is what `main` can compute, and nothing else counts.
2. **Merge first, test on `main`.** A change goes to `main` as soon as its
   author believes it works; nothing has to pass beforehand. The full tests run
   on `main` afterwards. A failure is fixed forward or the merge is reverted,
   at once.
3. **No other rules.** Adding one takes the owner's say-so and data showing it
   is needed.
