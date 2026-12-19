"""Normalize conversational and mathematical notation for Chalk."""

import re

_SUPER = '⁰¹²³⁴⁵⁶⁷⁸⁹'
_SUB = '₀₁₂₃₄₅₆₇₈₉'
_DIGITS = str.maketrans(_SUPER + _SUB, '0123456789'*2)
_SYMBOLS = str.maketrans({
    '×': '*', '·': '*', '÷': '/', '−': '-', '√': 'sqrt ',
    '≤': '<=', '≥': '>=', '≠': '!=',
    '½': '(1/2)', '¾': '(3/4)', '¼': '(1/4)', 'π': 'pi ',
    '[': '(', ']': ')', '{': '(', '}': ')',
})
_WORDS = {'times': '*', 'over': '/', 'plus': '+', 'minus': '-',
          'divided by': '/', 'equals': '=', 'squared': '^2', 'cubed': '^3'}


def normalize(text):
    """Return canonical notation with semicolons between complete clues."""
    text = re.sub(r'\b(please|what\s+is|find|calculate|solve)\b', ' ', text,
                  flags=re.I)
    text = re.sub(r'\b(where|given|if)\b', ';', text, flags=re.I)
    text = re.sub(r'\b(' + '|'.join(_WORDS) + r')\b',
                  lambda m: _WORDS[m[0].lower()], text, flags=re.I)
    text = re.sub(f'∫\\s*([{_SUB}]+)\\s*([{_SUPER}]+)',
                  lambda m: 'integral ' + m[1].translate(_DIGITS) + ' ' +
                  m[2].translate(_DIGITS) + ' ', text)
    text = re.sub(f'[{_SUPER}]+', lambda m: '^' + m[0].translate(_DIGITS) + ' ', text)
    text = text.translate(_SYMBOLS).replace('**', '^').replace('+/-', '±')

    # A bar where an operand is expected opens an absolute value.
    out = []
    stack = []
    previous = ''
    for char in text + ';':
        if char == '|' and '|' in stack:
            while stack.pop() != '|':
                out.append(')')
            char = ')'
            out.append(char)
        elif char == '|' and (not previous or previous in '(+-*/^=<>±'):
            out.append('abs(')
            stack.append('|')
            char = '('
        elif char in ';,:|':
            out.append(')'*len(stack) + ';')
            stack.clear()
            previous = ''
            continue
        elif char == ')':
            if stack and stack[-1] == '(':
                stack.pop()
                out.append(char)
        else:
            if char == '(':
                stack.append(char)
            out.append(char)
        if not char.isspace():
            previous = char
    return ''.join(out).strip(' ;')
