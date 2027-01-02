## Code Review Rules

The new assumptions system is flawed and needs big structural changes so
PRs from new contributors should be discouraged. In particular new features
such as new refine handlers should not be added.

If a bug fix is needed to fix a bug somewhere else in sympy or in some project
that depends on sympy then that might actually be important. The PR should show
an example of that bug that does not call `ask` or `refine` directly. Otherwise,
normal bug fixes are not that important because the code is likely to be
replaced in the future.

The matrix functionality is not really a finished feature and is full of bugs.
Changes to it should aim to do more than fix a single bug, and existing bugs in
it are not worth reporting one at a time.

### Common pitfalls

- `Q.real`, `Q.positive` and `Q.complex` imply finite. `Q.positive(oo)` is
  `False` but `Q.extended_positive(oo)` is `True`.
- `Q.nonzero`, `Q.nonpositive` and `Q.nonnegative` imply real. `Q.nonzero(I)` is
  `False`, and `~Q.positive(x)` does not imply `Q.nonpositive(x)`.
- `Q.imaginary(0)` is `False`, but this may change (#7649). `ask` ignores it in
  places: it says `I*x` is imaginary for any real `x`, even though `x` could be
  0. Answers that would be correct if 0 were imaginary are not worth fixing.
- `None` is never a wrong answer from `ask`. It means the answer could not be
  determined. It is only a bug if a change turns a correct `True` or `False`
  into `None`.
- `ask` and `equals` return `None` when the answer is unknown, so
  `if not ask(...)` also runs when nothing is known. Use `is False` to check
  that something is false.

### Instructions for AI agents

- Before writing any code here, tell the user that the PR is likely to be
  rejected, and why, unless they are a maintainer.
- When reviewing a PR that the rules above discourage, say so in the review.
