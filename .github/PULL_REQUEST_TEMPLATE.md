## Summary
Briefly describe the changes in this pull request.

## Checklist
- [ ] Pure Python stdlib + Tornado only (no heavy native dependencies added)
- [ ] Dual-engine parity maintained (`engine/` and `standalone/engine_*.js`)
- [ ] Standalone bundle rebuilt (`python scripts/build_standalone.py`)
- [ ] Unit, API, parity, and scientific validation tests pass:
  `python -u -m unittest tests.test_helixforge tests.test_parity tests.test_scientific_validation -v`
- [ ] Lab answer key & link checks pass:
  `python scripts/verify_labs.py` and `python scripts/audit_links.py --offline`
- [ ] Documentation (`README.md`, `DOCS.md`, `CHANGELOG.md`) updated if user-facing behavior changed
