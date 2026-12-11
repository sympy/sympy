======================================
A rolling disc using Lagrange's Method
======================================

We describe the disc with five generalized coordinates. Three angles specify
its orientation, and two coordinates locate its center horizontally. Rolling
without slipping imposes two constraints on the velocities. ::

  >>> from sympy import symbols, cos, solve, trigsimp
  >>> from sympy.physics.mechanics import *
  >>> mechanics_printing(pretty_print=False)
  >>> q1, q2, q3, x, y = dynamicsymbols('q1 q2 q3 x y')
  >>> t = symbols('t')
  >>> r, m, g = symbols('r m g', positive=True)

The kinematics are formed by a series of simple rotations. Each simple
rotation creates a new frame, and the next rotation is defined by the new
frame's basis vectors. This example uses a 3-1-2 series of rotations, or
Z, X, Y series of rotations. Angular velocity for this is defined using
the second frame's basis (the lean frame). ::

  >>> N = ReferenceFrame('N')
  >>> Y = N.orientnew('Y', 'Axis', [q1, N.z])
  >>> L = Y.orientnew('L', 'Axis', [q2, Y.x])
  >>> R = L.orientnew('R', 'Axis', [q3, L.y])

Take the ground as the horizontal plane through the origin O, with N.z pointing
up. The disc touches the ground when its center is at height r*cos(q2). ::

  >>> O = Point('O')
  >>> O.set_vel(N, 0)
  >>> Dmc = O.locatenew('Dmc', x*N.x + y*N.y + r*cos(q2)*N.z)
  >>> Dmc.set_vel(N, Dmc.pos_from(O).dt(N))

The material point on the rim that is instantaneously in contact with the
ground is displaced from the center by -r*L.z in the disc plane. Its
velocity follows from rigid body kinematics. Its vertical velocity already
vanishes, and its two horizontal components give the no-slip constraints. ::

  >>> C = Dmc.locatenew('C', -r*L.z)
  >>> contact_velocity = C.v2pt_theory(Dmc, N, R)
  >>> trigsimp(contact_velocity.dot(N.z))
  0
  >>> constraints = [contact_velocity.dot(axis) for axis in (N.x, N.y)]

Forming the inertia dyadic. ::

  >>> I = inertia(L, m / 4 * r**2, m / 2 * r**2, m / 4 * r**2)
  >>> mprint(I)
  m*r**2/4*(L.x|L.x) + m*r**2/2*(L.y|L.y) + m*r**2/4*(L.z|L.z)
  >>> BodyD = RigidBody('BodyD', Dmc, R, m, (I, Dmc))

Gravity acts downward, so the potential energy increases with the height of
the center. Pass the velocity constraints to Lagrange's method so that the
equations include the corresponding constraint forces. ::

  >>> BodyD.potential_energy = m*g*r*cos(q2)
  >>> Lag = Lagrangian(N, BodyD)
  >>> q = [q1, q2, q3, x, y]
  >>> lm = LagrangesMethod(Lag, q, nonhol_coneqs=constraints)
  >>> eqs = lm.form_lagranges_equations()

The last two equations describe horizontal translation. Solve them for the
multipliers, and differentiate the no-slip constraints to obtain the
horizontal accelerations. Substituting both results into the first three
equations leaves only the angular accelerations to solve for. ::

  >>> multipliers = solve(eqs[3:, :], list(lm.lam_vec))
  >>> horizontal = solve([c.diff(t) for c in constraints],
  ...                    [x.diff(t, 2), y.diff(t, 2)])
  >>> reduced = eqs[:3, :].subs(multipliers).subs(horizontal).applyfunc(trigsimp)
  >>> angular = [angle.diff(t, 2) for angle in (q1, q2, q3)]
  >>> solution = solve(reduced, angular)
  >>> for acceleration in angular:
  ...     mprint(trigsimp(solution[acceleration]))
  -2*q2'*q3'/cos(q2)
  4*g*sin(q2)/(5*r) + sin(2*q2)*q1'**2/2 + 6*cos(q2)*q1'*q3'/5
  (2*tan(q2)*q3' - 5*cos(q2)*q1'/3)*q2'
