# Contributing to HelixForge

Thank you for helping keep **HelixForge** a gold-standard teaching and research workbench! Because HelixForge runs identically as a Python/Tornado server **and** as a zero-install standalone browser bundle (`helixforge-standalone.html`), contributions follow a strict **dual-engine parity** workflow.

## 1. Local Setup

```bash
git clone https://github.com/Alphalite07/Helixforge.git
cd Helixforge
pip install -r requirements.txt
python server.py
```

## 2. Adding or Modifying an Algorithm

Whenever you add or change a computational method:

1. **Python backend (`engine/` + `server.py`)**: Implement using Python standard library math (no heavy native binary dependencies so students can run anywhere) and register the endpoint in `server.py`.
2. **Standalone JS engine (`standalone/engine_core.js` or `standalone/engine_bio2.js`)**: Mirror the exact mathematical formulation, return JSON keys, and route handler inside `handle(url, b)`.
3. **UI, Visualizations & Pedagogical Guide (`static/`)**:
   - Wire inputs/results in `static/index.html` and `static/js/app.js`.
   - Include governing equations, *Why This Design?*, *Considerations & Tradeoffs*, and verified primary literature DOIs in `MOD_GUIDES`.
   - If adding a course unit or graded practice challenge, register it in `static/js/course.js`.
4. **Rebuild the Standalone Bundle**:
   ```bash
   python scripts/build_standalone.py
   ```

## 3. Required Verification Checklist

Run all checks locally before opening a pull request (GitHub Actions CI enforces these automatically):

```bash
# 1. Python engine unit tests & live API tests
python -u -m unittest tests.test_helixforge.TestBioEngines -v
python -u -m unittest tests.test_helixforge.TestHelixForgeAPI -v

# 2. Cross-engine Python <-> Standalone JS numerical parity (30 endpoints)
python -u -m unittest tests.test_parity -v

# 3. Lab reference answers & deep-link audit
python scripts/verify_labs.py
python scripts/audit_links.py --offline

# 4. JavaScript syntax checks & bundle freshness
node --check standalone/engine_core.js
node --check standalone/engine_bio2.js
node --check static/js/viz.js
node --check static/js/hmm_workbench.js
node --check static/js/course.js
node --check static/js/app.js
python scripts/build_standalone.py
```

## 4. Citation & Licensing

All contributions are licensed under the [MIT License](LICENSE). See [`CITATION.cff`](CITATION.cff) for software citation metadata.
