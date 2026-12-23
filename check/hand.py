"""Exact check (sympy, rational arithmetic) of Section 3 of the paper: decay for 0 < beta <= 1/2 and growth for beta >= 9/10 with two quartic forms.
X = (beta y/x)^2, v = beta y/x, T = beta^2. A form V(x,y), divided by x^4, becomes a function of X and T; V(x +- beta y, x)/x^4 of v and T."""
from sympy import symbols, Rational as R, Poly, expand, fraction, together, discriminant
X, T, v, b, x, y = symbols('X T v b x y', positive=True)

def product_and_square(V):
    """V(x+by,x) V(x-by,x)/x^8 and V(x,y)^2/x^8 in the variables v, b, computed from the form itself"""
    f = lambda e: expand(expand(e).subs(y, v*x/b)/x**8)
    return f(V(x+b*y, x)*V(x-b*y, x)), f(V(x, y)**2)
def same(e, claim): return expand(e-claim.subs({X: v**2, T: b**2})) == 0
def no_root(p):     return Poly(p, X).count_roots(0, None) == 0 and Poly(p, X).eval(1) > 0           # Sturm's theorem

# decay: V = x^4 - b^2 x^2 y^2 + (3/2) b^4 y^4
V = lambda x, y: x**4-b**2*x**2*y**2+R(3, 2)*b**4*y**4
product, square = product_and_square(V)
F = X*(1+X/2)*(2-3*X+R(5, 2)*X**2)
claim = F+T*(2*(1-X)**2*(1+X)-T*(4+16*X+4*X**2))+3*T**3*(1+X)-R(9, 4)*T**4
assert same(square-product, claim)
assert discriminant(2-3*X+R(5, 2)*X**2, X) < 0                                                        # F >= 0
G = expand(4*(F+T*(2*(1-X)**2*(1+X)-T*(4+16*X+4*X**2))).subs(T, R(1, 4)))
assert expand(G-(5*X**4+6*X**3-11*X**2+2*X+1)) == 0
assert expand(G-(6*X*(X-R(4, 7))**2+R(2, 49)*X+5*X**4-R(29, 7)*X**2+1)) == 0 and R(29, 7)**2 < 20       # G > 0 by completing squares
assert no_root(G)
assert expand(V(b*y, 0)*V(-b*y, 0)) == b**8*y**8 and expand(V(0, y)**2) == R(9, 4)*b**8*y**8
print("decay for 0 < beta <= 1/2: identity, F, G and the case x = 0: ok")

# growth: V = x^4 + c b^2 y^4, c = 3/10
c = R(3, 10); V = lambda x, y: x**4+c*b**2*y**4
product, square = product_and_square(V)
P = (1-c**2/T**2)*X**4-4*X**3+(6+2*c*T-2*c/T)*X**2+(12*c*T-4)*X+2*c*T+c**2*T**2
assert same(product-square, P)
for k in Poly(P, X).all_coeffs():                                                                     # nondecreasing in T > 0
    n, d = fraction(together(k.diff(T))); assert all(z >= 0 for z in Poly(n, T).coeffs()) and all(z > 0 for z in Poly(d, T).coeffs())
P0 = expand(P.subs(T, R(81, 100))); a, _, e, f, g = Poly(P0, X).all_coeffs()
assert expand(P0-(X**2*(a*X**2-4*X+R(47, 10))+(e-R(47, 10))*X**2+f*X+g)) == 0
assert 16 < 4*a*R(47, 10) and f**2 < 4*(e-R(47, 10))*g and e > R(47, 10)                               # both squares positive
assert no_root(P0)
assert expand(V(b*y, 0)*V(-b*y, 0)) == b**8*y**8 and expand(V(0, y)**2) == c**2*b**4*y**8 and R(9, 10)**4 > c**2
print("growth for beta >= 9/10: identity, monotone coefficients, P at T = 81/100 and the case x = 0: ok")
print("P at T = 81/100: coefficients", [str(z) for z in (a, -4, e, f, g)])
