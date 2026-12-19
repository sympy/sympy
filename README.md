# Chalk

Chalk lets you type math the way you’d write it on paper. Enter an equation
like `2x + 5 = 15` and Chalk solves for `x`. If you already know the value
of another variable, include it on the same line.

You can use Chalk in a terminal or import it into a Python project.
[SymPy](https://www.sympy.org/) handles the calculations.

```text
chalk> 2x + 5 = 15
[5]
chalk> x² + y = 10, y = 6
[-2, 2]
```

The brackets hold the answers. The second problem has two because both
−2 and 2 give you 4 when you square them.

## Try it on your computer

You'll need Git and Python 3.10 or newer. Open a terminal and run these
commands one at a time.

```sh
git clone --branch chalk-python https://github.com/nnvrx10/Chalk.git
cd Chalk
python -m pip install .
python -m chalk
```

When you see `chalk>`, type a problem and press Enter. You can leave
the quotes and the prompt out. Type `quit` when you're done.

| Try typing | Answer |
| --- | --- |
| `what is 3 times 7` | `21` |
| `½ + ¾` | `5/4` |
| `√(9` | `3` |
| `2x + y = 10, y = 6, ?x` | `[2]` |
| `area under x^2 from 0 to 5` | `125/3` |

No ² key? Write `x^2` or `x**2`. If there are several letters in a
problem, use `?x` to say which one you're after. You can put that first,
too. Try `?x: y = 6, 2x + y = 10`.

Chalk understands a few common phrases. For a word problem, you'll still
need to write down the math. If you mean x times y, write `x*y`.
Chalk reads `xy` as one name.

## Using Chalk in Python

```python
from chalk import chalk, parse_chalk

answers, explanation = chalk("x² + y = 10, y = 6", explain=True)
print(answers)      # [-2, 2]
print(explanation)  # Substituted y = 6, then solved x^2 + y = 10 for x
print(parse_chalk("2x = 4"))  # Eq(2*x, 4)
```

The explanation tells you how Chalk read the question. It leaves out
the individual algebra steps. Use `parse_chalk` when you want to work
with the equation yourself.

## Running the tests

From the project folder, run these commands.

```sh
python -m pip install ".[test]"
python -m pytest tests
```

## License

Chalk is available under the [MIT license](LICENSE).
