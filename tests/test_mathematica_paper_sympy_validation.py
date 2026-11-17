"""Independent SymPy cross-validation of the three supplied Mathematica papers."""
from fractions import Fraction
import random
import pytest
import sympy as sp
from g9prsf.cubic_eliminant import polynomial_resultant


def test_quadratic_three_point_coefficients_match_published_formulas():
    t1,t2,t3=sp.symbols("t1 t2 t3")
    X1,X2,X3,Y1,Y2,Y3=sp.symbols("X1 X2 X3 Y1 Y2 Y3")
    den=(t1-t2)*(t1-t3)*(t2-t3)
    def coeffs(Z1,Z2,Z3):
        return (
            (t3*(Z2-Z1)+t2*(Z1-Z3)+t1*(Z3-Z2))/den,
            (t1**2*(Z2-Z3)+t3**2*(Z1-Z2)+t2**2*(Z3-Z1))/den,
            (t3*(t2*(t2-t3)*Z1+t1*(t3-t1)*Z2)+t1*(t1-t2)*t2*Z3)/den,
        )
    paper_x=coeffs(X1,X2,X3)
    paper_y=coeffs(Y1,Y2,Y3)
    V=sp.Matrix([[z**2,z,1] for z in (t1,t2,t3)])
    solved_x=V.inv()*sp.Matrix([X1,X2,X3])
    solved_y=V.inv()*sp.Matrix([Y1,Y2,Y3])
    for actual,expected in zip(paper_x,solved_x,strict=True):
        assert sp.cancel(actual-expected)==0
    for actual,expected in zip(paper_y,solved_y,strict=True):
        assert sp.cancel(actual-expected)==0


def test_quadratic_two_point_two_slope_formulas_match_sympy_solution():
    t1,t2=sp.symbols("t1 t2")
    X1,X2,Y1,Y2,m1,m2=sp.symbols("X1 X2 Y1 Y2 m1 m2")
    den=(t1-t2)**2*(m1-m2)
    pa=(-(X1-X2)*(m1+m2)+2*Y1-2*Y2)/den
    pb=2*(t1*((X1-X2)*m1-Y1+Y2)+t2*((X1-X2)*m2-Y1+Y2))/den
    pc=(t1**2*X2*(m1-m2)+t2**2*X1*(m1-m2)+2*t1*t2*(-X1*m1+X2*m2+Y1-Y2))/den
    pe=(m2*(2*(X2-X1)*m1+Y1-Y2)+(Y1-Y2)*m1)/den
    pf=(2*m2*((t1+t2)*(X1-X2)*m1+t1*(Y2-Y1))+2*t2*(Y2-Y1)*m1)/den
    pg=(2*t1*t2*(m2*((X2-X1)*m1+Y1)-Y2*m1)+t1**2*Y2*(m1-m2)+t2**2*Y1*(m1-m2))/den
    system=sp.Matrix([
        [t1**2,t1,1,0,0,0],[t2**2,t2,1,0,0,0],
        [0,0,0,t1**2,t1,1],[0,0,0,t2**2,t2,1],
        [-2*m1*t1,-m1,0,2*t1,1,0],
        [-2*m2*t2,-m2,0,2*t2,1,0],
    ])
    solved=system.inv()*sp.Matrix([X1,X2,Y1,Y2,0,0])
    paper=(pa,pb,pc,pe,pf,pg)
    for actual,expected in zip(paper,solved,strict=True):
        assert sp.cancel(actual-expected)==0
    for ti,mi in ((t1,m1),(t2,m2)):
        assert sp.cancel((2*pe*ti+pf)-mi*(2*pa*ti+pb))==0


def test_quadratic_paper_eliminant_is_negative_of_sympy_resultant():
    t=sp.symbols("t")
    a,b,c,e,f,g=sp.symbols("a b c e f g")
    alpha,beta,chi,epsilon,phi,gamma=sp.symbols("alpha beta chi epsilon phi gamma")
    p=(a-alpha)*t**2+(b-beta)*t+(c-chi)
    q=(e-epsilon)*t**2+(f-phi)*t+(g-gamma)
    A,B,C=a-alpha,b-beta,c-chi
    D,E,F=e-epsilon,f-phi,g-gamma
    # Compact factorization of the paper's displayed expanded polynomial.
    paper= -((A*F-C*D)**2-(A*E-B*D)*(B*F-C*E))
    assert sp.expand(paper+sp.resultant(p,q,t))==0


def test_cubic_paper_eliminant_matches_independent_sympy_sylvester_routes():
    t=sp.symbols("t")
    A,B,C,D,E,F,G,H=sp.symbols("A B C D E F G H")
    p=A*t**3+B*t**2+C*t+D
    q=E*t**3+F*t**2+G*t+H
    S=sp.Matrix([
        [A,B,C,D,0,0],[0,A,B,C,D,0],[0,0,A,B,C,D],
        [E,F,G,H,0,0],[0,E,F,G,H,0],[0,0,E,F,G,H],
    ])
    determinant=S.det(method="domain-ge")
    assert sp.expand(determinant-sp.resultant(p,q,t))==0
    # Leading terms transcribed from the published expansion (second spline zero).
    expanded=sp.Poly(determinant,A,B,C,D,E,F,G,H)
    terms={
        D**3*E**3:-1, C*D**2*E**2*F:1, B*D**2*E*F**2:-1,
        A*D**2*F**3:1, C**2*D*E**2*G:-1,
        B*D**2*E**2*G:2, B*C*D*E*F*G:1, A*D**2*E*F*G:-3,
    }
    for monomial,coefficient in terms.items():
        assert expanded.coeff_monomial(monomial)==coefficient


def test_cubic_implementation_matches_sympy_on_deterministic_exact_cases():
    t=sp.symbols("t")
    rng=random.Random(20261117)
    for _ in range(70):
        dp,dq=rng.randint(1,3),rng.randint(1,3)
        p=[rng.randint(-5,5) for _ in range(dp)]
        q=[rng.randint(-5,5) for _ in range(dq)]
        p.append(rng.choice([-5,-4,-3,-2,-1,1,2,3,4,5]))
        q.append(rng.choice([-5,-4,-3,-2,-1,1,2,3,4,5]))
        P=sum(value*t**i for i,value in enumerate(p))
        Q=sum(value*t**i for i,value in enumerate(q))
        expected=sp.resultant(P,Q,t)
        # SymPy may order unequal-degree inputs by degree. Correct the
        # standard antisymmetry sign to match our explicit p-first matrix.
        degree_p, degree_q = len(p)-1, len(q)-1
        sign = -1 if degree_p < degree_q and (degree_p*degree_q)%2 else 1
        assert polynomial_resultant(p,q)==Fraction(int(expected)*sign,1)


def test_cubic_coordinate_difference_formulation_matches_sympy():
    t=sp.symbols("t")
    rng=random.Random(11913)
    for _ in range(30):
        first_x=[rng.randint(-4,4) for _ in range(4)]
        first_y=[rng.randint(-4,4) for _ in range(4)]
        second_x=[rng.randint(-4,4) for _ in range(4)]
        second_y=[rng.randint(-4,4) for _ in range(4)]
        p=[first_x[i]-second_x[i] for i in range(4)]
        q=[first_y[i]-second_y[i] for i in range(4)]
        P=sum(value*t**i for i,value in enumerate(p))
        Q=sum(value*t**i for i,value in enumerate(q))
        expected=sp.resultant(P,Q,t)
        # The p-first Sylvester determinant and SymPy can differ by the
        # standard (-1)^(mn) factor when the input degrees are reordered.
        degree_p=max((i for i,value in enumerate(p) if value), default=-1)
        degree_q=max((i for i,value in enumerate(q) if value), default=-1)
        sign=-1 if degree_p < degree_q and degree_p >= 0 and degree_q >= 0 and (degree_p*degree_q)%2 else 1
        assert polynomial_resultant(p,q)==Fraction(int(expected)*sign,1)


@pytest.mark.parametrize("p,q",[
    ((Fraction(1,2),Fraction(2,3)),(Fraction(-3,5),Fraction(7,4))),
    ((1,-2,3),(2,0,-1)),
    ((-1,2,0,3),(4,-2,1,-1)),
])
def test_rational_specializations_match_sympy(p,q):
    t=sp.symbols("t")
    def expr(values):
        return sum((sp.Rational(v.numerator,v.denominator) if isinstance(v,Fraction) else v)*t**i
                   for i,v in enumerate(values))
    expected=sp.resultant(expr(p),expr(q),t)
    actual=polynomial_resultant(p,q)
    assert actual==Fraction(int(expected.p),int(expected.q))
