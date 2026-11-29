# Lean formalization (stub)

**Not compiled yet.** This folder holds statements only, each proved with `sorry`. Task [T-04](../TASKS/T-04-lean.md) turns them into proofs and adds a CI build.

Versions are pinned to match J. Kehoe's MIT-licensed [graviton-root-cones](https://github.com/jimpeebles/graviton-root-cones) library (Lean and Mathlib v4.32.2), so its cut, flow and root-cone theorems can be reused with credit.

```bash
cd lean && lake build     # once the files compile; the first build downloads Mathlib
```
