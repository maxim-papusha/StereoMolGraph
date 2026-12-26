Graph JSON
==========

Use :mod:`stereomolgraph.io.json` for all four graph types. The reader freezes
graphs by default. Pass ``freeze=False`` to keep editing a graph.

.. doctest::

   >>> from io import StringIO
   >>> from stereomolgraph.io import json
   >>> graph = json.loads('{"MolGraph":{"Atoms":[[1,"C",13]],"Bonds":[]}}')
   >>> graph.get_atom_isotope(1)
   13
   >>> stream = StringIO()
   >>> json.dump(graph, stream)
   >>> stream.getvalue() == json.dumps(graph)
   True
   >>> json.load(StringIO(stream.getvalue()), freeze=False).frozen
   False

For a file, pass an open text stream to ``load`` or ``dump``. The writer keeps
atom IDs. To compare numbered graphs, first apply
:doc:`canonical atom numbering <algorithms/canon>`.

The reader accepts earlier string keys for stereo sites, separate reaction
bond lists, site-based stereo changes and the former ``NonRotatableBond``
name. A fleeting bond stored only as an ordinary bond has no recoverable
change label. Existing imports of ``stereomolgraph.experimental.JSONHandler``
continue to work.

.. automodule:: stereomolgraph.io.json
   :members: dump, dumps, load, loads, JSONHandler
