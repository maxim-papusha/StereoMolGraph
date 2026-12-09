Isomorphism
===========

Subgraph matching
-----------------

Pass ``subgraph=True`` to match a source pattern to an induced subgraph of the
target. Bonds and non-bonds between matched atoms must agree, including bond
reaction labels. Additional target atoms and bonds to those atoms are allowed.
Equal-sized graphs are supported; an empty pattern has one empty mapping.

With ``stereo=True``, each atom or bond stereodescriptor in the pattern must
admit the corresponding target configuration through ``Stereo.includes()``.
Undefined pattern parity therefore accepts compatible defined configurations.
A defined pattern configuration requires an equivalent defined target
configuration. Missing pattern stereo imposes no constraint, so additional
target stereo is allowed. ``None`` ligand slots remain literal placeholders.

Also pass ``stereo_change=True`` for reaction stereo changes. Each required
descriptor must match at the same stage: formed, broken, or fleeting.
Comparisons are deferred until every real atom of a descriptor is mapped.

.. code-block:: python

    from stereomolgraph.algorithms.isomorphism import vf2pp_all_isomorphisms

    mappings = vf2pp_all_isomorphisms(
        pattern, target, subgraph=True, stereo=True, stereo_change=True
    )

The example assumes stereo reaction graphs. For molecular stereo graphs, omit
``stereo_change=True``. Full-graph matching retains strict stereo equality.
Default atom labels are atom types. Supplied labels must be comparable between
the pattern and target; colors refined over the whole graph can depend on
additional target neighbors and exclude otherwise valid subgraph matches.

.. automodule:: stereomolgraph.algorithms.isomorphism
    :members:
