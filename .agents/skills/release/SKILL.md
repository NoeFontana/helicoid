---
name: release
description: >-
  Cut a helicoid 0.0.x release following record 0100 (changelog archival,
  workspace and crate dependency version bumps, OIDC crates.io publish, and
  GitHub release verification).
---

# Release Workflow (`0100`)

Run from clean `main`; every `0.0.x` release may break callers (`SUPPORT.md`),
and a release is cut only from committed state on `main`.

## 1. Release PR (`release: X.Y.Z`)

1. Move the previous version's section out of `CHANGELOG.md` into
   `docs/changelog/PREV.md` (adjust relative links from `docs/` to `](../`)
   and add its index bullet at the bottom of `CHANGELOG.md`.
2. Stamp `CHANGELOG.md`'s `[Unreleased]` as `## [X.Y.Z] - YYYY-MM-DD` with a
   concise summary paragraph first (keep a fresh `## [Unreleased]` above it).
3. Update versions in lockstep:
   - `Cargo.toml` (`[workspace.package].version`)
   - `[workspace.dependencies]` pins for `helicoid`, `helicoid-linalg`, and
     `helicoid-spline`
   - `AGENTS.md` and `SUPPORT.md` current-release mentions
4. Regenerate lockfile: `cargo update --workspace`.
5. Preview release notes: `cargo xtask release-notes X.Y.Z`.

## 2. Verify locally before opening PR

```bash
just lint && just audit && just test && just msrv && just no-std && just wasm && just doc && just determinism
```

## 3. Publish & verify after PR merges

1. On updated `main`: run `just publish-check`.
2. Tag and push: `git tag -a vX.Y.Z -m "release: X.Y.Z" && git push origin vX.Y.Z`.
3. Watch `.github/workflows/release.yml` (`notes` -> OIDC `publish` for
   `helicoid-linalg`, `helicoid`, `helicoid-spline` -> `github-release`) and
   confirm `conclusion == "success"` via `gh run view`.
