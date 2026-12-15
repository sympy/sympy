===========
Control API
===========

lti
===

.. module:: sympy.physics.control.lti

.. autofunction:: create_transfer_function

.. autoclass:: TransferFunctionBase
   :members:

.. autoclass:: TransferFunction
   :members:

.. autoclass:: DiscreteTransferFunction
   :members:

.. autoclass:: Series
   :members:

.. autoclass:: Parallel
   :members:

.. autoclass:: Feedback
   :members:

.. autoclass:: TransferFunctionMatrix
   :members:

.. autoclass:: MIMOSeries
   :members:

.. autoclass:: MIMOParallel
   :members:

.. autoclass:: MIMOFeedback
   :members:

.. autofunction:: create_state_space

.. autoclass:: StateSpaceBase
   :members:

.. autoclass:: StateSpace
   :members:

.. autoclass:: DiscreteStateSpace
   :members:

.. autofunction:: gbt

.. autofunction:: bilinear

.. autofunction:: forward_diff

.. autofunction:: backward_diff


controllers
===========

.. module:: sympy.physics.control.controllers

.. autoclass:: PIDController
   :members:

.. autofunction:: get_pid_asymptotic_stability_conditions
