#!/usr/bin/env python3
"""Exact calculations for On a virtual object that does not exist, v4 (2026-12-13).

Requires Python 3.10+ and SymPy 1.14 (tested with Python 3.12.16).
Run with python3 On_a_virtual_object_that_does_not_exist_v4_Checks.py
Add --audit-model to repeat the supplementary matrix tests in Appendix B.
J.P. McCarthy directed this work. ChatGPT developed the new argument and
prepared the program. These calculations are distinct from human verification.
Test.even and Test.odd implement Propositions 4.1 and 4.2.
Labels in the word calculations start at 0. The mathematical labels start at 1.
All decisions use integers, rational numbers, or rational functions over QQ.
The printed decimals are for comparison with the tables in the manuscript.
"""
from functools import cache
from fractions import Fraction
from itertools import product
from math import isqrt
import sys
import sympy
from sympy.polys.fields import field

Q = Fraction

def require(statement, message):
    if not statement:
        raise ArithmeticError(message)

def recurrence(parameter, degree, first_shift):
    values = [Q(1), parameter-first_shift]
    for _ in range(2, degree+1):
        values.append((parameter-2)*values[-1]-values[-2])
    return values

def sqrt_bound(number, upper=True, digits=24):
    number = Q(number)
    shift = max(0,(number.denominator.bit_length()-number.numerator.bit_length()+1)//2)
    scale = 10**digits * (1<<shift)
    floor = isqrt(number.numerator*scale**2//number.denominator)
    return Q(floor + int(upper), scale)

class Test:
    """The two sides of the ordered comparison in the manuscript."""
    def __init__(self, points, degree, character, top=None):
        self.n, self.x, self.k = points+Q(0), character+Q(0), degree
        self.m = degree//2
        n, x = self.n, self.x
        self.d = recurrence(n, self.m+3, 1)
        self.l = recurrence(n, self.m+3, 2)
        self.f = [v/q for v,q in zip(recurrence(x,self.m+3,1),self.d)]
        self.g = [v/q for v,q in zip(recurrence(x,self.m+3,2),self.l)]
        self.exact_top = top or {}

    def lam(self,i):
        return self.n-2*self.n*self.l[i-1]/self.d[i]

    def kap(self,i):
        return 1-2*self.d[i-1]/(self.n*self.l[i-1])

    def top(self,r):
        if r in self.exact_top:
            return self.exact_top[r]
        n,x,i = self.n,self.x,r//2
        if r%2:
            return x*(1-x/n)*self.l[i]
        return self.d[i-1]*(n-1-(x-1)**2/(n-1)-n*(x-x*x/n)/(n-2))

    def lower(self,r):
        i = r//2
        if r%2:
            return self.x**2*self.top(r-1)/self.lam(i)
        return self.top(r-1)/self.kap(i)

    def odd(self, symbolic=False, transposition_index=None):
        n,x,m = self.n,self.x,self.m
        lhs = (self.f[m]-self.f[m+1])**2/(1/self.d[m]-1/self.d[m+1])
        if m%2:
            lhs *= x*x/n
        a,b = self.lower(m)/self.d[m-1], self.top(m)/self.d[m]
        top_target, lower_target = self.top(m+2), self.lower(m+2)
        if transposition_index is not None:
            require(a>b,'Incidence-space estimate needs a>b')
            rhs = (a-b)*transposition_index + b*(top_target+lower_target)
        elif symbolic:
            rhs = (a+b)*top_target + b*lower_target
        else:
            rhs = max(a,b)*top_target + b*lower_target
        return lhs,rhs

    def even_data(self, sharpen_target=False):
        n,x,m = self.n,self.x,self.m
        u = (m-1)//2 if m%2 else m//2+1
        v = m-u
        C = (1/self.l[m-1]-1/self.l[m])/n
        a = self.lam(v)*C
        if m%2:
            e2 = 1/self.kap(u)
            target = self.top(m+2)+self.lower(m+2)
        else:
            e2 = x*x/self.lam(v)
            target = self.d[u]*(1-self.f[1]**2)
            if sharpen_target:
                target = min(target,self.top(m+2)+self.lower(m+2))
        lhs = (x*(self.g[m-1]-self.g[m])/n)**2/C
        return lhs,a,e2*self.top(m)**2,self.top(m-1)*target/self.d[m-1]

    def even(self,symbolic=False, refined=False):
        lhs,a,weight,other = self.even_data(sharpen_target=refined)
        inv_d = 1/self.d[self.m]
        if symbolic:
            # From sqrt(a*(a+4/d)) <= a+2/d.
            return lhs, weight*(a+2*inv_d)+other
        def D2(z):
            za = z*a
            return (za+2*inv_d+sqrt_bound(za*(za+4*inv_d)))/2
        if not refined:
            return lhs, weight*D2(1)+other
        # The lower input is the one with the shared colour when m=4.
        require(self.m==4,'The interval calculation is used at degree eight')
        bounds=[]
        for j in range(20):
            hi,lo = Q(j+1,20),Q(j,20)
            bounds.append((sqrt_bound(weight*hi*D2(hi))
                           + sqrt_bound((1-lo)*other))**2)
        return lhs,max(bounds)

def general_comparison(test,symbolic=False):
    return test.odd(symbolic) if test.k%2 else test.even(symbolic)

def check_classical_ranges():
    require(Q(17,20)**16*14 > 1/(4*(1-Q(1,13))**2),'large-order tail')
    require(Q(13**7,2)<Q(4,3)**64,'small-order tail')
    rational_field, variable = field('y',sympy.QQ)
    for k in range(7,17):
        test = Test(16+variable,k,14+variable)
        lhs,rhs = general_comparison(test,True)
        diff = (lhs/rhs)-1
        for pol in [diff.numer,diff.denom]:
            require(pol(0)>0 and min(pol.values())>0,
                    f'polynomial coefficients, degree {k}')
    remaining=[]
    for n in range(7,16):
        for k in range(7,130):
            lhs,rhs = general_comparison(Test(n,k,n-2))
            if lhs<=rhs:
                remaining.append((n,k))
    require(remaining==[(7,k) for k in range(7,12)],'classical exceptions')
    print('Classical comparison leaves',remaining)

def fixed_patterns(length, n=7):
    """Orbits under permutations of 2,...,n-1. Labels 0 and 1 are kept."""
    def extend(prefix,next_colour):
        if len(prefix)==length:
            yield prefix
            return
        for label in range(min(n,next_colour+1)):
            yield from extend(prefix+(label,),max(next_colour,label+1))
    return list(extend((),2))

def canonical(word):
    relabel={0:0,1:1}
    return tuple(relabel.setdefault(label,len(relabel)) for label in word)

def transposition(label, a=0, b=1):
    return a+b-label if label==a or label==b else label

def palindrome_sum(values, index, length, a, b, n=7):
    total=0
    for first in product(range(n),repeat=length//2):
        second=tuple(transposition(i,a,b) for i in reversed(first))
        middles=[(j,) for j in range(n) if j not in (a,b)] if length%2 else [()]
        for middle in middles:
            total+=values[index[canonical(first+middle+second)]]
    return total

def projected_palindrome(length,n=7):
    words=fixed_patterns(length,n)
    index={word:i for i,word in enumerate(words)}
    neighbours=[]
    equal=[]
    for pos in range(length):
        neighbours.append([[index[canonical(w[:pos]+(v,)+w[pos+1:])] for v in range(n)]
                           for w in words])
        if pos+1<length:
            equal.append([int(w[pos]==w[pos+1]) for w in words])
    def local_projection(generator,values):
        i=generator//2
        if generator%2:
            return [a*b for a,b in zip(values,equal[i])]
        return [sum(values[j] for j in row)/n for row in neighbours[i]]
    values = [Q(all(w[i]==transposition(w[-1-i]) for i in range((length+1)//2)))
              for w in words]
    # Add local constraints in increasing order. Each correction is in the
    # image of the last applied local projection. It is perpendicular to W_r.
    lambdas=[Q(1)]
    for j in range(1,2*length-1):
        lambdas.append(1/(1-lambdas[-1]/n))
    for j,weight in enumerate(lambdas):
        previous=values
        values=previous.copy()
        correction=previous
        multiplier=Q(1)
        for t in range(j,-1,-1):
            correction=local_projection(t,correction)
            multiplier*=-lambdas[t]
            values=[a+multiplier*b for a,b in zip(values,correction)]
    # Independently certify the projection from the defining kernel.
    # Membership and the form of the corrections identify the answer uniquely.
    for j in range(2*length-1):
        require(not any(local_projection(j,values)),f'kernel condition {(length,j)}')
    return [palindrome_sum(values,index,length,a,b,n) for a,b in [(0,1),(0,2),(2,3)]]

def check_seven_points():
    norms={}
    incidence=None
    for r in range(2,7):
        same,meet,disjoint=projected_palindrome(r)
        norms[r]=same
        if r==5:
            incidence=Q(2,3)*(same-2*meet+disjoint)
    expected = [Q(4,3), Q(1070,203), Q(560680,92713), Q(3535087400,141591933),
                Q(6841101136480,236667544773)]
    require(list(norms.values()) == expected, 'seven-point projection table')
    print('Squared projection norms',norms)
    print('Incidence component',incidence)
    require(incidence==Q(4211056,339549),'degree-five incidence value')
    for k in range(7,12):
        test=Test(7,k,5,norms)
        if k%2:
            lhs,rhs=test.odd(transposition_index=incidence if k==7 else None)
        else:
            lhs,rhs=test.even(refined=(k==8))
        floor = {7: 1172, 8: 1017, 9: 1119, 10: 1172, 11: 1230}[k]
        require(lhs/rhs > Q(floor,1000), f'seven-point table in degree {k}')
        print(f'N=7, degree {k}, lower/upper ratio {float(lhs/rhs):.9f}')

def submasks(mask):
    subset=mask
    while True:
        yield subset
        if subset==0:
            return
        subset=(subset-1)&mask

def check_principal_graph():
    unit=10**8
    ceiling=237*unit//50
    def step(total):
        if total>=ceiling:
            return ceiling
        return min(ceiling,ceiling*unit//(ceiling-total))
    def iterate(count):
        result=0
        for _ in range(count):
            result=step(result)
        return result

    @cache
    def forest(mask):
        # A nonempty forest. Either one tree carries every demand or two
        # nonempty pieces of the set of demands can be assigned separately.
        value=tree(mask,False)
        for subset in submasks(mask):
            if subset and subset!=mask:
                value=min(value,tree(subset,False)+forest(mask^subset))
        return value

    @cache
    def tree(mask,infinite):
        if mask==0:
            return iterate(100) if infinite else unit
        below=mask>>1
        choices=[]
        if mask%2==0:
            choices.append(tree(below,infinite))
        for subset in submasks(below):
            choices.append(tree(subset,infinite)+forest(below^subset))
        return step(min(choices))

    masks=[v for v in range(1,1<<12,2)
           if all(v&(3<<j) for j in range(11))]
    require(len(masks) == 233, 'number of admissible depth patterns')
    low=min(tree(v,True) for v in masks)
    upper=ceiling-iterate(5)
    require((low,upper)==(332611381,331895385),'opposite graph bounds')
    print('Admissible depth patterns',len(masks),'bounds in 1e-8 units',low,upper)

def check_six_points():
    x=Q(237,50)
    ratios=[]
    for k in range(7,66):
        test=Test(6,k,x)
        if k%2:
            m=test.m
            require(test.lower(m)/test.d[m-1]>=test.top(m)/test.d[m],
                    'ordering of odd estimates')
        lhs,rhs=general_comparison(test)
        require(lhs>rhs,f'six-point test in degree {k}')
        ratios.append((lhs/rhs,k))
    require(Q(7,5)**32/16>136,'six-point tail')
    print('Smallest six-point ratios',
          [(k,round(float(z),9)) for z,k in sorted(ratios)[:3]])
    smallest = sorted(ratios)[:3]
    require([(k, int(10**5*r)) for r,k in smallest] ==
            [(7,102154), (8,104888), (9,114078)], 'six-point table')


def check_finite_obstruction():
    moments=[1,1,2,5,14,42,132]
    cubic=[9,-29,18,-3]
    coefficients=[sum(cubic[i]*cubic[j] for i in range(4) for j in range(4)
                      if i+j==k) for k in range(7)]
    require(coefficients==[81,-522,1165,-1098,498,-108,9],'cubic square')
    require(sum(a*b for a,b in zip(coefficients,moments))==23,'moment obstruction')
    require(Q(405,17)>23,'finite-group contradiction')

def check_operator_example():
    """Direct word-kernel projections and Gaussian-rational matrix products."""
    from sympy import I, Matrix, Rational, eye, zeros

    n = 6
    identity = eye(2)
    projections = [
        Matrix([[1, 0], [0, 0]]),
        Matrix([[1, 1], [1, 1]]) / 2,
        Matrix([[1, -2*I], [2*I, 4]]) / 5,
    ]
    row_order = [0, 2, 1, 3, 4, 5]

    def entry(row, column):
        row = row_order[row]
        if row // 2 != column // 2:
            return zeros(2)
        projection = projections[row // 2]
        return projection if row == column else identity - projection

    diagonal = [entry(a, a) for a in range(n)]
    character = sum(diagonal, zeros(2))
    commutator = character*diagonal[0] - diagonal[0]*character
    require(commutator != zeros(2), 'noncommuting character witness')

    @cache
    def from_kernel(length, first=-1, last=-1):
        if length == 0:
            return Matrix([[int(first < 0 or last < 0 or first != last)]])
        all_words = list(product(range(n), repeat=length))
        words = [w for w in all_words if w[0] != first and w[-1] != last
                 and all(a != b for a, b in zip(w, w[1:]))]
        rows = []
        for pos in range(length):
            deleted = [w[:pos] + w[pos+1:] for w in words]
            rows.extend([[int(word == key) for word in deleted]
                         for key in sorted(set(deleted))])
        columns = Matrix(rows).nullspace()
        result = zeros(n**length)
        if columns:
            basis = Matrix.hstack(*columns)
            projection = basis*(basis.T*basis).inv()*basis.T
            coordinates = [all_words.index(w) for w in words]
            for i, row in enumerate(coordinates):
                for j, column in enumerate(coordinates):
                    result[row, column] = projection[i, j]
        return result

    def trace(core, projection):
        return sum((matrix*projection[j, i] for i, j, matrix in core
                    if projection[j, i]), zeros(2))

    def polynomial(length, shift):
        previous, current = identity, character-shift*identity
        for _ in range(1, length):
            previous, current = current, (character-2*identity)*current-previous
        return current if length else identity

    def equal(left, right, message):
        require((left-right).applyfunc(sympy.expand) == zeros(2), message)

    for r in (1, 2):
        words = list(product(range(n), repeat=r))
        core = []
        for i, row in enumerate(words):
            for j, column in enumerate(words):
                matrix = identity
                for a, b in zip(row, column):
                    matrix = matrix*entry(a, b)
                if matrix != zeros(2):
                    core.append((i, j, matrix))
        ordinary = from_kernel(r)
        first = [from_kernel(r, a) for a in range(n)]
        both = [[from_kernel(r, a, b) for b in range(n)] for a in range(n)]
        first_trace = sum((diagonal[a]*trace(core, first[a]) for a in range(n)),
                          zeros(2))
        both_trace = sum((diagonal[a]*trace(core, both[a][b])*diagonal[b]
                          for a in range(n) for b in range(n)), zeros(2))
        equal(trace(core, ordinary), polynomial(r, 1), 'ordinary trace')
        equal(first_trace, character*polynomial(r, 2), 'first endpoint trace')
        equal(both_trace, character*polynomial(r+1, 1), 'two endpoint trace')
        for a, b in [(0, 0), (0, 1)]:
            indices = [i for i, w in enumerate(words) if w[-1] == b]
            scale = Rational(4, 5) if r == 1 else Rational(15, 19)
            require(first[a].extract(indices, indices) == scale*from_kernel(r-1, a, b),
                    'equal or unequal endpoint compression')
        require(ordinary.rank() == (5 if r == 1 else 19), 'unconditioned rank')
        if r == 2:
            require((both[0][0].rank(), both[0][1].rank()) == (11, 12),
                    'two-point boundary ranks')
        if r == 1:
            # S on the shared letter. Flatten in cyclic path order.
            matrix = [[zeros(2) for _ in range(n)] for _ in range(n)]
            for i, j in product(range(n), repeat=2):
                value = -character*entry(i, j)
                for a in range(n):
                    for row, col, operator in core:
                        scalar = first[a][i, row]*first[a][col, j]
                        if scalar:
                            value += scalar*diagonal[a]*operator
                matrix[i][j] = value
            values = [matrix[i][j] for i, j in product(range(n), repeat=2)]
            for row in from_kernel(2).tolist():
                equal(sum((c*v for c, v in zip(row, values) if c), zeros(2)),
                      zeros(2), 'shared-letter lower compression')
        if r == 2:
            flip = zeros(n*n)
            for i, j in product(range(n), repeat=2):
                flip[n*i+j, n*j+i] = 1
            restricted = ordinary*flip*ordinary
            require(restricted.trace() == -1, 'classical flip signature')
            tensor = restricted + ordinary/19
            density = tensor*tensor.T
            density /= density.trace()
            require(density != ordinary/19, 'degree-four boundary counterexample')
            require(density == Rational(10,171)*(ordinary+restricted)/2
                    + Rational(9,190)*(ordinary-restricted)/2,
                    'boundary density eigenvalues')
            # J* on two equal central slots. Check all of W_3 directly
            # through the nullspace of its singleton cappings on admissible words.
            admissible = [(i, a, j) for i, a, j in product(range(n), repeat=3)
                          if i != a and a != j]
            values = []
            for i, a, j in admissible:
                row, col = a*n+i, a*n+j
                terms = [ordinary[row, t]*operator for t, s, operator in core
                         if s == col and ordinary[row, t]]
                values.append(sum(terms, zeros(2)) - diagonal[a]*entry(i, j))
            constraints = []
            for pos in range(3):
                deleted = [w[:pos]+w[pos+1:] for w in admissible]
                constraints.extend([[int(w == t) for w in deleted]
                                    for t in sorted(set(deleted))])
            spanning = Matrix(constraints).nullspace()
            require(len(spanning) == 71, 'dimension of W_3')
            for vector in spanning:
                equal(sum((c*v for c, v in zip(vector, values) if c), zeros(2)),
                      zeros(2), 'duplicated-letter lower compression')
        print(f'Direct operator model in length {r}: ranks, boundary and lower compressions, three traces passed')

if __name__=='__main__':
    print('Python',sys.version.split()[0], 'SymPy',sympy.__version__)
    if '--audit-model' in sys.argv:
        check_operator_example()
    check_classical_ranges()
    check_seven_points()
    check_principal_graph()
    check_six_points()
    check_finite_obstruction()
    print('All exact comparisons passed.')
