"""Finite audit of Theorem 1. Pure integer arithmetic and rational functions."""
from math import prod
if not __debug__: raise RuntimeError("Enable assertions.")

def determinant(M):
    # Fraction-free elimination with exact divisions.
    A=[row[:] for row in M]
    last=1
    for i in range(len(A)-1):
        a=A[i][i]
        assert a!=0
        for j in range(i+1,len(A)):
            for h in range(i+1,len(A)):
                A[j][h],err=divmod(a*A[j][h]-A[j][i]*A[i][h],last)
                assert err==0
        last=a
    return A[-1][-1]

def eval_form(t,j,k,n):
    # w is the transpose of the j-th coordinate matrix.
    # ell reads entry k of t w t. t is a flat row-major matrix.
    a,b=divmod(j,n)
    i,h=divmod(k,n)
    return t[i*n+b]*t[a*n+h]

shapes=nodes=entries=0
for m in range(1,7):
    for n in range(1,7):
        q=m*n
        d=2*q-1
        shapes+=1
        M=[]
        for s in range(1,2*q):
            t=[s**(1+i*n+j) for i in range(m) for j in range(n)]
            row=[eval_form(t,0,k,n) for k in range(q)]
            row+=[eval_form(t,j,q-1,n) for j in range(1,q)]
            assert row==[s**h for h in range(2,2*q+1)]
            M.append(row)
            nodes+=1
            for j in range(q):
                for k in range(q):
                    assert eval_form(t,j,k,n)==s**(2+j+k)
                    entries+=1
        expected=prod(s*s for s in range(1,d+1))*prod(j-i for j in range(1,d+1) for i in range(1,j))
        assert determinant(M)==expected and expected>0
        # The final node is beta, with beta**(2*q+1)=2.
        # Distinct powers live in the formal power basis of the quotient.
        D=2*q+1
        assert list(range(2,D))==[2+h for h in range(d)]
        # First d probes fail with W=L=1.
        assert [row[0] for row in M]==[s*s for s in range(1,d+1)]
print("Matrix shapes:",shapes)
print("Integer nodes:",nodes)
print("Coordinate-pair products:",entries)
print("All scaled Vandermonde determinants matched exactly.")
print("The algebraic degree and random threshold use proofs in the note.")
