import unittest
from mixed_orbit import Curve, INF

def affine(C, P, Q):
    if P is None: return Q
    if Q is None: return P
    p=C.p
    x,y=P
    u,v=Q
    if x == u:
        if (y+v)%p==0: return None
        m=(3*x*x+C.a)*pow(2*y,-1,p)%p
    else:
        m=(v-y)*pow(u-x,-1,p)%p
    a=(m*m-x-u)%p
    return a,(m*(x-a)-y)%p

class Orbit(unittest.TestCase):
    def test_bad_curves(self):
        for args in [(3,2,1),(9,0,1),(7,0,0),(5,2.,2),(True,0,2)]:
            with self.assertRaises(ValueError):Curve(*args)
    def test_all_small(self):
        for p in (5,7,11):
            for a in range(p):
                for b in range(p):
                    if (4*a**3+27*b**2)%p==0:continue
                    C=Curve(p,a,b)
                    pts=[None]+[(x,y) for x in range(p) for y in range(p)
                                if (y*y-x**3-a*x-b)%p==0]
                    for P in pts:
                        w=INF if P is None else (4*P[0],8*P[1],2)
                        self.assertEqual(C.normalize(C.add(w,Q) for Q in pts),
                                         [affine(C,P,Q) for Q in pts])
    def test_long(self):
        C=Curve(17,2,2)
        P=(5,1)
        Q=None
        for W in C.multiples(P,250):
            Q=affine(C,P,Q)
            self.assertEqual(Q,W)
    def test_infinity(self):
        C=Curve(17,2,2)
        self.assertEqual(C.multiples(None,4),[None]*4)
        self.assertEqual(C.normalize([]),[])
        self.assertEqual(C.multiples((5,1),0),[])
    def test_invalid(self):
        C=Curve(17,2,2)
        for p in [(0,0),True,(True,1),(1,)]:
            with self.assertRaises(ValueError): C.add(INF,p)
        for w in [(0,0,0),(1,2,0),(1,2,3,4),(1,1,1.0)]:
            with self.assertRaises(ValueError): C.normalize([w])
        with self.assertRaises(ValueError): C.multiples((5,1),-1)
    def test_negative(self):
        C=Curve(17,2,2)
        self.assertEqual(C.multiples((-12,-16),50),C.multiples((5,1),50))
    def test_two_torsion(self):
        C=Curve(11,1,0)
        self.assertEqual(C.multiples((0,0),4),[(0,0),None,(0,0),None])
