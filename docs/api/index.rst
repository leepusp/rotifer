API reference
=============

This reference is generated from the docstrings of the installed
``rotifer`` package. The :doc:`data access section </db/index>` is the
curated entry point for the ``rotifer.db`` subpackage documented below.

Modules that cannot currently be imported are not listed here; see the
`issue tracker <https://github.com/leepusp/rotifer/issues>`_ for the details.

Data access (rotifer.db)
------------------------

.. autosummary::
   :toctree: generated

   rotifer.db
   rotifer.db.core
   rotifer.db.methods
   rotifer.db.delegator
   rotifer.db.parallel
   rotifer.db.cli
   rotifer.db.neighbors
   rotifer.db.ncbi
   rotifer.db.ncbi.entrez
   rotifer.db.ncbi.ftp
   rotifer.db.ncbi.mirror
   rotifer.db.ncbi.utils
   rotifer.db.local
   rotifer.db.local.core
   rotifer.db.local.easel
   rotifer.db.local.ete3
   rotifer.db.sql
   rotifer.db.sql.sqlite3
   rotifer.db.uniprot
   rotifer.db.uniprot.webapi
   rotifer.db.uniprot.webapi.idmapping

Core infrastructure
-------------------

.. autosummary::
   :toctree: generated

   rotifer
   rotifer.core
   rotifer.core.cli
   rotifer.core.functions
   rotifer.core.io.ftp
   rotifer.core.log
   rotifer.core.logger
   rotifer.core.methods
   rotifer.core.time

Genomes and annotation
----------------------

.. autosummary::
   :toctree: generated

   rotifer.genome
   rotifer.genome.blocks
   rotifer.genome.data
   rotifer.genome.io
   rotifer.genome.utils

Sequence and interval utilities
-------------------------------

The :doc:`io section </io/index>` is the curated entry point for ``rotifer.io``.
The :doc:`search results page </io/search>` describes the standard table of ``rotifer.io.search``.

.. autosummary::
   :toctree: generated

   rotifer.interval.architecture
   rotifer.interval.utils
   rotifer.io
   rotifer.io.blast
   rotifer.io.dali
   rotifer.io.dalidat
   rotifer.io.hhsuite
   rotifer.io.hmmer
   rotifer.io.phobius
   rotifer.io.search

Command line tools
------------------

Each command in ``bin/`` is a thin wrapper (``rotifer.cli.<command>``)
around a library function documented here or above.

.. autosummary::
   :toctree: generated

   rotifer.cli
   rotifer.tools.alignments
   rotifer.tools.domains
   rotifer.tools.rrsw
   rotifer.tools.tables

Graphs and networks
-------------------

The :doc:`graphs section </graph/index>` is the curated entry point for
``rotifer.graph`` and ``rotifer.view.network``.

.. autosummary::
   :toctree: generated

   rotifer.graph
   rotifer.graph.network
   rotifer.view.network

Data manipulation and taxonomy
------------------------------

The :doc:`pandas section </pandas/index>` is the curated entry point for ``rotifer.pandas``.
The :doc:`taxonomy section </taxonomy/index>` is the curated entry point
for ``rotifer.taxonomy``.

.. autosummary::
   :toctree: generated

   rotifer.pandas
   rotifer.pandas.text
   rotifer.pandas.blocks
   rotifer.pandas.yaml_blocks
   rotifer.pandas.display
   rotifer.pandas.functions
   rotifer.taxonomy
   rotifer.taxonomy.utils

Other subpackages
-----------------

.. autosummary::
   :toctree: generated

   rotifer.pipeline
   rotifer.view
   rotifer.view.functions
