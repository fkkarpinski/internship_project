"""Reusable code for the HaloTag-MOR DMS reanalysis.

The notebooks share their project-root discovery, cohort definition, chemistry
helpers, statistical helpers and manifest handling through this package instead
of repeating them. Notebooks add ``<root>/src`` to ``sys.path`` and then import
from here, so no installation step is required.

Submodules
----------
``paths``
    Project-root discovery and canonical directory locations.
``data``
    Raw-table loaders, validation, and the authors' analysis cohort.
``chem``
    SMILES handling, fingerprints, descriptors and similarity matrices.
``stats``
    Reliability, multiple-testing, partial correlation and power helpers.
``manifest``
    Input checksums and cross-notebook run verification.
"""

from . import chem, data, manifest, paths, stats
