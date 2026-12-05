"""barcodeid — the BarcodeID engine as a package.

The historical monolith `src/barcodeid_engine.py` remains the entry point and
re-exports this package's public API; see that shim for the compatibility
contract. Modules here import strictly one-way (config at the bottom,
cli at the top) — no cycles.
"""

VERSION = "1.0"
#: Release this engine + shipped database are tagged as (D65-2: make_web_bundle.py reads it here).
RELEASE = "v1.0"
