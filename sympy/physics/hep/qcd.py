"""
Module for Quantum Chromodynamics (QCD) and SU(3)_C color algebra.

Provides symbolic representations of the Gell-Mann matrices, SU(3) Lie
algebra generators, structure constants, quadratic Casimir invariants,
and one-loop renormalization group running of the strong coupling.
"""
from __future__ import annotations

from typing import TYPE_CHECKING

from sympy.core.numbers import I, Integer, Rational, pi
from sympy.core.symbol import Symbol
from sympy.core.sympify import sympify
from sympy.functions.elementary.exponential import log
from sympy.functions.elementary.miscellaneous import sqrt
from sympy.matrices.dense import Matrix
from sympy.matrices.expressions.trace import trace

if TYPE_CHECKING:
    from sympy.core.expr import Expr


def gell_mann_matrices() -> list[Matrix]:
    r"""
    Return the eight Gell-Mann matrices $\lambda^1, \dots, \lambda^8$.

    The Gell-Mann matrices form a Hermitian, traceless basis for the
    fundamental representation of the $\mathfrak{su}(3)$ Lie algebra,
    normalized such that $\operatorname{Tr}(\lambda^a \lambda^b) = 2 \delta^{ab}$.

    Returns
    =======

    list[Matrix]
        A list of eight $3 \times 3$ SymPy ``Matrix`` objects corresponding
        to $\lambda^1$ through $\lambda^8$.

    Examples
    ========

    >>> from sympy import trace
    >>> from sympy.physics.hep.qcd import gell_mann_matrices
    >>> lam = gell_mann_matrices()
    >>> len(lam)
    8
    >>> lam[0]
    Matrix([
    [0, 1, 0],
    [1, 0, 0],
    [0, 0, 0]])
    >>> trace(lam[7])
    0
    >>> trace(lam[2] * lam[2])
    2

    References
    ==========

    .. [1] M. Gell-Mann, "Symmetries of Baryons and Mesons",
           Phys. Rev. 125, 1067 (1962).
    .. [2] M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum
           Field Theory*, Westview Press, 1995, Chapter 15.
    """
    s3 = sqrt(3)
    return [
        Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        Matrix([[0, -I, 0], [I, 0, 0], [0, 0, 0]]),
        Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        Matrix([[0, 0, -I], [0, 0, 0], [I, 0, 0]]),
        Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        Matrix([[0, 0, 0], [0, 0, -I], [0, I, 0]]),
        Matrix([[1 / s3, 0, 0], [0, 1 / s3, 0], [0, 0, -2 / s3]]),
    ]


def su3_generators() -> list[Matrix]:
    r"""
    Return the eight fundamental generators $T^a = \lambda^a / 2$ of $SU(3)$.

    They satisfy the canonical normalization
    $\operatorname{Tr}(T^a T^b) = \frac{1}{2} \delta^{ab}$ and the commutation
    relations $[T^a, T^b] = i f^{abc} T^c$.

    Returns
    =======

    list[Matrix]
        A list of eight $3 \times 3$ Hermitian matrices $T^1, \dots, T^8$.

    Examples
    ========

    >>> from sympy import I, simplify, trace
    >>> from sympy.physics.hep.qcd import su3_generators
    >>> T = su3_generators()
    >>> trace(T[0] * T[0])
    1/2
    >>> simplify(T[0] * T[1] - T[1] * T[0] - I * T[2])
    Matrix([
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0]])
    """
    return [m / 2 for m in gell_mann_matrices()]


def su3_structure_constants() -> tuple[dict[tuple[int, int, int], Expr], dict[tuple[int, int, int], Expr]]:
    r"""
    Compute the antisymmetric ($f^{abc}$) and symmetric ($d^{abc}$) structure
    constants of $\mathfrak{su}(3)$ using 1-based indices $a, b, c \in \{1, \dots, 8\}$.

    Defined via the commutator and anticommutator of the Gell-Mann matrices:

    .. math::
        f^{abc} = -\frac{i}{4} \operatorname{Tr}([\lambda^a, \lambda^b] \lambda^c),
        \qquad
        d^{abc} = \frac{1}{4} \operatorname{Tr}(\{\lambda^a, \lambda^b\} \lambda^c).

    Returns
    =======

    tuple[dict[tuple[int, int, int], Expr], dict[tuple[int, int, int], Expr]]
        A pair ``(f_abc, d_abc)`` of dictionaries mapping sorted index triples
        ``(a, b, c)`` (with $1 \le a < b < c \le 8$ for $f^{abc}$ and
        $1 \le a < b \le c \le 8$ for $d^{abc}$) to their non-zero symbolic values.

    Examples
    ========

    >>> from sympy.physics.hep.qcd import su3_structure_constants
    >>> f_abc, d_abc = su3_structure_constants()
    >>> f_abc[(1, 2, 3)]
    1
    >>> f_abc[(4, 5, 8)]
    sqrt(3)/2
    >>> d_abc[(1, 1, 8)]
    sqrt(3)/3
    """
    lam = gell_mann_matrices()
    f_abc: dict[tuple[int, int, int], Expr] = {}
    d_abc: dict[tuple[int, int, int], Expr] = {}

    for a in range(8):
        for b in range(a, 8):
            acomm = lam[a] * lam[b] + lam[b] * lam[a]
            for c in range(b, 8):
                d_val = trace(acomm * lam[c]).simplify() / 4
                if d_val != 0:
                    d_abc[(a + 1, b + 1, c + 1)] = d_val

        for b in range(a + 1, 8):
            comm = lam[a] * lam[b] - lam[b] * lam[a]
            for c in range(b + 1, 8):
                f_val = (-I * trace(comm * lam[c])).simplify() / 4
                if f_val != 0:
                    f_abc[(a + 1, b + 1, c + 1)] = f_val

    return f_abc, d_abc


def su3_casimir_factors(n_c: int | Expr = 3) -> dict[str, Expr]:
    r"""
    Return the quadratic Casimir invariants and Dynkin index for $SU(N_c)$.

    Parameters
    ==========

    n_c : int or Expr, optional
        Number of colors $N_c$ (default is ``3`` for QCD). May be a symbolic
        ``Symbol`` to obtain general $SU(N_c)$ group-theory factors.

    Returns
    =======

    dict[str, Expr]
        Dictionary with keys ``'C_A'`` ($C_A = N_c$), ``'C_F'``
        ($C_F = \frac{N_c^2 - 1}{2 N_c}$), ``'T_F'`` ($T_F = 1/2$), and
        ``'dim_adj'`` ($N_c^2 - 1$).

    Examples
    ========

    >>> from sympy import Symbol
    >>> from sympy.physics.hep.qcd import su3_casimir_factors
    >>> su3_casimir_factors(3)
    {'C_A': 3, 'C_F': 4/3, 'T_F': 1/2, 'dim_adj': 8}
    >>> N = Symbol('N', positive=True)
    >>> su3_casimir_factors(N)['C_F']
    (N**2 - 1)/(2*N)
    """
    nc = sympify(n_c)
    tf = Rational(1, 2)
    cf = ((nc**2 - 1) / (2 * nc)).simplify()
    ca = nc.simplify()
    return {
        "C_A": ca,
        "C_F": cf,
        "T_F": tf,
        "dim_adj": (nc**2 - 1).simplify(),
    }


def qcd_beta0(n_f: int | Expr = 6, n_c: int | Expr = 3) -> Expr:
    r"""
    Return the one-loop coefficient $\beta_0$ of the QCD renormalization group
    beta function:

    .. math::
        \beta_0 = \frac{11 C_A - 4 T_F n_f}{3}.

    Asymptotic freedom holds whenever $\beta_0 > 0$ (i.e., $n_f < 16.5$ for $N_c = 3$).

    Parameters
    ==========

    n_f : int or Expr, optional
        Number of active quark flavors (default is ``6``).
    n_c : int or Expr, optional
        Number of colors (default is ``3``).

    Returns
    =======

    Expr
        The symbolic one-loop beta function coefficient $\beta_0$.

    Examples
    ========

    >>> from sympy.physics.hep.qcd import qcd_beta0
    >>> qcd_beta0(6)
    7
    >>> qcd_beta0(5)
    23/3
    """
    nf = sympify(n_f)
    factors = su3_casimir_factors(n_c)
    return ((11 * factors["C_A"] - 4 * factors["T_F"] * nf) / 3).simplify()


def qcd_running_coupling(
    q2: Expr | None = None,
    lambda_qcd: Expr | None = None,
    n_f: int | Expr = 5,
    n_c: int | Expr = 3,
) -> Expr:
    r"""
    Return the one-loop running strong coupling $\alpha_s(Q^2)$:

    .. math::
        \alpha_s(Q^2) = \frac{4\pi}{\beta_0 \ln(Q^2 / \Lambda_{\text{QCD}}^2)}.

    Parameters
    ==========

    q2 : Expr, optional
        Momentum transfer squared $Q^2$. Defaults to ``Symbol('Q2', positive=True)``.
    lambda_qcd : Expr, optional
        QCD scale parameter $\Lambda_{\text{QCD}}$. Defaults to
        ``Symbol('Lambda_QCD', positive=True)``.
    n_f : int or Expr, optional
        Number of active quark flavors (default is ``5``).
    n_c : int or Expr, optional
        Number of colors (default is ``3``).

    Returns
    =======

    Expr
        Symbolic expression for $\alpha_s(Q^2)$.

    Examples
    ========

    >>> from sympy import Symbol
    >>> from sympy.physics.hep.qcd import qcd_running_coupling
    >>> Q2, L = Symbol('Q2', positive=True), Symbol('Lambda', positive=True)
    >>> qcd_running_coupling(Q2, L, n_f=5)
    12*pi/(23*log(Q2/Lambda**2))

    References
    ==========

    .. [1] D. J. Gross and F. Wilczek, "Ultraviolet Behavior of Non-Abelian
           Gauge Theories", Phys. Rev. Lett. 30, 1343 (1973).
    .. [2] H. D. Politzer, "Reliable Perturbative Results for Strong
           Interactions?", Phys. Rev. Lett. 30, 1346 (1973).
    """
    q2_sym = sympify(q2) if q2 is not None else Symbol("Q2", positive=True)
    lam_sym = sympify(lambda_qcd) if lambda_qcd is not None else Symbol("Lambda_QCD", positive=True)
    b0 = qcd_beta0(n_f=n_f, n_c=n_c)
    return (4 * pi) / (b0 * log(q2_sym / lam_sym**2))


def qcd_hadronic_r_ratio(
    flavors: tuple[str, ...] = ("u", "d", "s", "c", "b"),
    n_c: int | Expr = 3,
) -> Expr:
    r"""
    Return the tree-level hadronic $R$-ratio in $e^+ e^-$ annihilation:

    .. math::
        R = \frac{\sigma(e^+ e^- \to \text{hadrons})}{\sigma(e^+ e^- \to \mu^+ \mu^-)}
          = N_c \sum_{q} Q_q^2.

    Parameters
    ==========

    flavors : tuple[str, ...], optional
        Kinematically accessible quark flavors among ``'u'``, ``'d'``, ``'s'``,
        ``'c'``, ``'b'``, ``'t'`` (default is the five flavors below top threshold).
    n_c : int or Expr, optional
        Number of quark colors (default is ``3``).

    Returns
    =======

    Expr
        Exact rational or symbolic value of the $R$-ratio.

    Examples
    ========

    >>> from sympy.physics.hep.qcd import qcd_hadronic_r_ratio
    >>> qcd_hadronic_r_ratio(('u', 'd', 's'))
    2
    >>> qcd_hadronic_r_ratio(('u', 'd', 's', 'c', 'b'))
    11/3
    """
    charges = {
        "u": Rational(2, 3),
        "c": Rational(2, 3),
        "t": Rational(2, 3),
        "d": Rational(-1, 3),
        "s": Rational(-1, 3),
        "b": Rational(-1, 3),
    }
    unknown = [q for q in flavors if q not in charges]
    if unknown:
        raise ValueError(f"Unknown quark flavor(s): {unknown!r}")
    nc = sympify(n_c)
    return (nc * sum((charges[q] ** 2 for q in flavors), Integer(0))).simplify()
