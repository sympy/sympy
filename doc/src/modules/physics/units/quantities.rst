===================
Physical quantities
===================

.. automodule:: sympy.physics.units.quantities

.. autoclass:: Quantity
   :members:

-----------------------------
Conversion between quantities
-----------------------------

.. automodule:: sympy.physics.units.util

.. autofunction:: convert_to

-----------------------
Finding available units
-----------------------

You can use ``find_unit`` to look up available units by providing
a unit name, a unit object, a dimension name, or a Dimension object.

All built-in unit definitions are stored in
``sympy.physics.units.definitions.unit_definitions``.

.. currentmodule:: sympy.physics.units

.. autofunction:: find_unit
