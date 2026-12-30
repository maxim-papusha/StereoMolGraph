Graph JSON
==========

Use :mod:`stereomolgraph.io.json` for all four graph types. The reader freezes
graphs by default. Pass ``freeze=False`` to keep editing a graph.

.. doctest::

   >>> from io import StringIO
   >>> from stereomolgraph import MolGraph
   >>> from stereomolgraph.io import json
   >>> graph = MolGraph()
   >>> graph.add_atom(1, "C", isotope=13)
   >>> json.loads(json.dumps(graph)).get_atom_isotope(1)
   13
   >>> stream = StringIO()
   >>> json.dump(graph, stream)
   >>> stream.getvalue() == json.dumps(graph)
   True
   >>> json.load(StringIO(stream.getvalue()), freeze=False).frozen
   False

For a file, pass an open text stream to ``load`` or ``dump``. Each document
contains the format ``version`` (currently 1), graph ``type`` and graph ``data``.
The writer keeps atom IDs. To compare numbered graphs, first apply
:doc:`canonical atom numbering <algorithms/canon>`.

Atom and bond attributes
------------------------

All four graph types preserve extra atom and bond attributes with JSON-compatible
values. The writer stores the element and optional isotope mass number in
``Atoms``. It writes extra attributes in ``Atom Attributes`` as ``[id, attributes]``
and in ``Bond Attributes`` as ``[[i, j], attributes]``, with numeric atom IDs.
Sites without extra attributes have no entry in these sections.

.. doctest::

   >>> from stereomolgraph import CondensedReactionGraph
   >>> reaction = CondensedReactionGraph()
   >>> reaction.add_atom(7, "C", isotope=13, charge=-1)
   >>> reaction.add_atom(3, "H")
   >>> reaction.add_formed_bond(7, 3, bond_order=1)
   >>> restored = json.loads(json.dumps(reaction))
   >>> restored.get_atom_attribute(7, "charge")
   -1
   >>> restored.get_bond_attribute(3, 7, "bond_order")
   1

For reaction graphs, ``Changes`` records which bonds break, exist only at the
transition state or form. Extra attributes on these bonds stay in the same
``Bond Attributes`` section as those on unchanged bonds.

Using Python's json module
--------------------------

Use the standard library's ``cls`` argument to include graphs in larger documents
or to choose formatting options such as ``indent``.

.. doctest::

   >>> import json as stdjson
   >>> from stereomolgraph.io.json import JSONDecoder, JSONEncoder
   >>> record = {"name": "carbon-13", "graphs": [graph]}
   >>> text = stdjson.dumps(record, cls=JSONEncoder, indent=2)
   >>> result = stdjson.loads(text, cls=JSONDecoder, freeze=False)
   >>> result["graphs"][0].get_atom_isotope(1)
   13
   >>> result["graphs"][0].frozen
   False

The decoder recognizes objects with exactly the keys ``version``, ``type`` and
``data`` and one of the four graph type names. It leaves other objects as
dictionaries by default. Use ``stereomolgraph.io.json.load`` or ``loads`` when
the entire document must be a single graph.

Migrating experimental files
-----------------------------

``stereomolgraph.experimental.JSONHandler`` is deprecated. Use it to read
unversioned files, then save a new copy with ``json.dump``.

.. code-block:: python

   from stereomolgraph.experimental import JSONHandler
   from stereomolgraph.io import json

   with open("legacy.json", encoding="utf-8") as source:
       graph = JSONHandler.json_deserialize(source.read())
   with open("converted.json", "x", encoding="utf-8") as target:
       json.dump(graph, target)

The experimental reader accepts string stereo keys, separate reaction bond
lists, site-based stereo changes and the former ``NonRotatableBond`` name.
A fleeting bond stored only as an ordinary bond has no recoverable change label.

.. automodule:: stereomolgraph.io.json
   :members: dump, dumps, load, loads, JSONEncoder, JSONDecoder
