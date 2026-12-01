#!/usr/bin/env python3
"""Check the refined tail expansion and the extreme-rank monotonicity proof.

The symbolic checks require SymPy. The numerical check evaluates exact
population concordances via verify.py; only the final display is rounded.
"""
from fractions import Fraction
from math import factorial, prod

import sympy as sp

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify import kendall_integral, spearman_integral


def check(condition, message="check failed"):
    """Exit with status 1 if a verification fails (works under python -O)."""
    if not condition:
        raise SystemExit("FAILED: " + message)


def symbolic_checks():
    n, m, a, b, h = sp.symbols("n m a b h")
    D = (2*n-1)*(3*n+1)*(3*n+2)
    A = (7*n+1)/D
    B = (2*n+1)*(n+1)**2/(3*D)
    p = 56*n**3+32*n**2-11*n-5
    q = 3*(7*n+1)/p
    check(sp.cancel(q*(1+B)-A) == 0, 'sp.cancel(q*(1+B)-A) == 0')

    # Chen (2007), Theorem 2, equation (6), and
    # h_n = 3 - 6(2n-1)(1-4a_n). Eliminate a_n.
    an = (1-(3-h)/(6*(2*n-1)))/4
    a_next = (2*n/(3*(2*n+1)) - (2*n+1)*(n-1)/(3*(3*n+2)*(3*n+1))
              - (n+1)**2*an/(3*(3*n+2)*(3*n+1)))
    check(sp.cancel(3-6*(2*n+1)*(1-4*a_next) - (A-B*h)) == 0, 'sp.cancel(3-6*(2*n+1)*(1-4*a_next) - (A-B*h)) == 0')

    # Sun (2017), Theorem 5, eq. (12), with b_n = 6(2n-1)n!^3/(3n)!.
    # Factorials are positive at n>=2, enabling gamma simplifications.
    t = sp.symbols("t", integer=True, positive=True)
    norm = 6*(2*t-1)*sp.factorial(t)**3/sp.factorial(3*t)
    sun = ((7*t+1)*sp.binomial(2*t-2, t-1)*sp.binomial(3*t, t-1)
           /(t**2*(t+1)**2))
    check(sp.simplify(sp.combsimp(norm.subs(t,t+1)*sun) - A.subs(n,t)) == 0, 'sp.simplify(sp.combsimp(norm.subs(t,t+1)*sun) - A.subs(n,t))')
    check(sp.simplify(sp.combsimp(norm.subs(t,t+1)/norm) - B.subs(n,t)) == 0, 'sp.simplify(sp.combsimp(norm.subs(t,t+1)/norm) - B.subs(n,t)')

    remainder = sp.cancel((A-B*q.subs(n,n-1)-q.subs(n,n+1))
                          *D*p.subs(n,n-1)*p.subs(n,n+1)/16)
    polynomial = (n**4*(2548*n**2-1764*n-6260) + 1608*n**3
                  + 2614*n**2 - 141*n - 108)
    check(sp.expand(remainder-polynomial) == 0, 'sp.expand(remainder-polynomial) == 0')
    check(all(c>0 for c in sp.Poly(polynomial.subs(n,n+2), n).all_coeffs()), 'all(c>0 for c in sp.Poly(polynomial.subs(n,n+2), n).all_coef')

    M = m*(m-1)/2
    S, T = m*a+M, m*b+M
    t = a+b
    result = (-m*t*(t-1)/2 - t*M - m*(m-1)*(m-2)/6
              + (t+m-1)*(S+T) - ((a+m)*S+(b+m)*T)/2 - S*T/m)
    check(sp.expand(result-m*(m-1)*(3*a+3*b+m-5)/12) == 0, 'sp.expand(result-m*(m-1)*(3*a+3*b+m-5)/12) == 0')
    print("Verified Sun and Chen recurrences, the induction sign and the general relative coefficient.")


def leading_integral(m, a):
    M = m*(m-1)//2
    val = Fraction(prod(factorial(r) for r in range(m)), 2**M)
    for k in range(1, a):
        for h in range(m):
            val *= Fraction(2*k+h, 2*k)
    return val


def opposite_tail_checks():
    for a,b in ((1,2), (2,3)):
        for m in (2,3):
            M = m*(m-1)//2
            C = (factorial(m)*leading_integral(m,a)*leading_integral(m,b)
                 /prod(factorial(r) for r in range(m)))
            target = Fraction(m*(m-1)*(3*a+3*b+m-5), 12)
            print(f"(m,a,b)=({m},{a},{b}), C={C}, expected correction {target}")
            errors = []
            for n in (40,80,160,320):
                tau = kendall_integral(n, a, n-b+1)
                value = tau if m == 2 else 3*tau-2*spearman_integral(n, a, n-b+1)
                observed = n*(n**M*value/C-1)
                errors.append(abs(observed - target))
                print(f"  n={n:3d} effective coefficient {float(observed):.7f}")
            check(all(j<i for i,j in zip(errors,errors[1:])), 'all(j<i for i,j in zip(errors,errors[1:]))')
            check(errors[-1] < Fraction(1,10), 'errors[-1] < Fraction(1,10)')


if __name__ == "__main__":
    symbolic_checks()
    opposite_tail_checks()
