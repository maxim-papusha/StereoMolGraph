Isomorphism
===========

Induced subgraph matching
-------------------------

Use ``vf2pp_all_isomorphisms(pattern, target, subgraph=True)`` to preserve bonds
and non-bonds between mapped atoms. Neighbors outside the match are allowed.
Equal-sized graphs are valid, and an empty pattern yields one empty mapping.
Use atom labels that remain comparable when the target has extra neighbors.

With ``stereo=True``, each pattern descriptor must include the target
configuration. Undefined parity accepts compatible configurations. An absent
descriptor imposes no constraint, and lone-pair slots remain literal.
With ``stereo_change=True``, reaction stereo must also match at the same stage
(formed, broken or fleeting). Full-graph matching uses strict stereo equality.

.. automodule:: stereomolgraph.algorithms.isomorphism
    :members:
