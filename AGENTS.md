# AGENTS.md — rules for agents working on this repository

This repository is part of the South Atlantic Cyclone Monitor project. The project's
rules, queue, decisions and handoffs live in
[`daniloceano/cyclone_monitor_south_atlantic`](https://github.com/daniloceano/cyclone_monitor_south_atlantic)
(`AGENTS.md` and `docs/live/`); they apply here too. In short:

- Work in a branch and a pull request; never force-push or rewrite history.
- Code, comments and documentation in English.
- **No data in Git.** Data live on Swell and in published releases.
- **Provenance first:** no input enters the build without an entry in
  `metadata/sources.json` (origin, authors, DOI/URL, version, access date, licence,
  variables, Swell path, transforms).
- **Science is Danilo's:** the selection rule, masks and any scientific definition
  change only with his recorded decision.
- **IDs:** keep the source's track identifiers unchanged. Never associate IDs between
  catalogues without evidence.
- **No hard-coded cyclone counts.**
- Never commit passwords, tokens or other secrets.
