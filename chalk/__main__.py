"""Read one line of math at a time from the terminal."""

from . import chalk


def main():
    print("Try 2x + 5 = 15 or type quit to leave.")
    while True:
        try:
            line = input("chalk> ").strip()
        except (EOFError, KeyboardInterrupt):
            break
        if line.lower() in ('quit', 'exit'):
            break
        if line:
            try:
                print(chalk(line))
            except (ValueError, NotImplementedError) as exc:
                print(exc)


if __name__ == '__main__':
    main()
