# The critical determinant degree cutoff for Pisot shifts

Let $\rho=1.324717957\ldots$ be the real root of $A=X^3-X-1$. Let $P$ range over the distinct monic noncyclotomic irreducible factors of $`X^n H\pm H^*`$, where $H$ is the minimal polynomial of any Pisot number, $n\ge3$, and $`H^*(X)=X^{\deg H}H(1/X)`$. Write $d=\deg P$ and $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ for the ratio of the two coefficient-shift Gram determinants.

**There are effectively only finitely many such $P$ with $R(P)\le\rho^2$.** Thus their degree-counting series, counting each distinct factor once, is a computable polynomial at the critical threshold itself. For the single seed $A$ that polynomial is exactly $3z^{10}$. Over all seeds the measure condition $M(P)\le\rho$ admits infinitely many factors, already from $A$. The determinant distinction comes from a finite-width contribution of a root on the unit circle. [Gram determinants, the subcritical classification and the measure threshold](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#where-the-large-degree-tail-begins)

## The contribution of one root on the circle

For a monic polynomial $P$ replace each exterior root $\alpha$ by $1/\bar\alpha$, leaving all other roots unchanged, and let $P_0$ be the resulting monic polynomial. On the unit circle $|P|=M(P)|P_0|$. The square root of $\Delta_k/\Delta_{k-1}$ is the least coefficient two-norm of $PQ$ for monic $Q$ of degree $k-1$. This follows by projecting the last shift off the earlier ones. Parseval allows us to use the circle norm. Suppose $P$ vanishes at a point $\zeta$ of modulus one, and write $P_0Q=X^N+\sum_{i<N}b_iX^i$ with $N=k+d-1$. Evaluation at $\zeta$ and Cauchy–Schwarz imply $1\le N\sum_{i<N}|b_i|^2$. Consequently

```math
             \frac{\Delta_k(P)}{\Delta_{k-1}(P)}
                    \ge M(P)^2\left(1+\frac{1}{k+d-1}\right).
                                                                    \tag{1}
```

The comparison holds at every $k\ge1$ and needs only one such $\zeta$. [Variational characterization and complementary Gram matrices](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

If $P$ has $r\ge1$ **distinct** roots on the unit circle, one can also use their number, without a spacing condition. With the same $N=k+d-1$,

```math
          \frac{\Delta_k(P)}{\Delta_{k-1}(P)}
                    \ge M(P)^2\frac{2N+1}{2N+1-r}.                    \tag{2}
```

For a window of $W=N+1$ consecutive integers, take the span of the $r$ vectors with entries $\bar\zeta^j$ for these roots. Its dimension is $r$ by Vandermonde. The diagonal of the orthogonal projection at a site is the supremum of the fraction of squared norm at that site among vectors in this span. At the two endpoints this value is the same number $h$, since reversing the window and conjugating preserves the span. Shifting the window also preserves the value. On $2W-1$ consecutive sites every site is an endpoint of a subwindow of length $W$. Restricting an exponential sum to this subwindow decreases its norm, so the projection diagonal on the long window is at most $h$ at every site. Its trace gives $r\le(2W-1)h$.

The coefficient vector of $P_0Q$ is orthogonal to the span on the short window, and its last entry is one. Projecting the last coordinate vector onto the orthogonal complement and applying Cauchy–Schwarz gives $1\le(1-h)\lVert P_0Q\rVert_2^2$. This proves (2). The use of reflection retains the factor $M(P)^2$. [Related endpoint projection for the original power columns](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md#an-unconditional-bound-at-widths-proportional-to-the-degree)

For Salem minimal polynomials $r=d-2$, so at $k=d^2$ the lower bound in (2) gives a fractional increase over $M(P)^2$ of at least $(1/2+o(1))/d$. In particular, if such degrees tend to infinity and $M(P)=b-o(1/d)$ for fixed $b>1$, their determinant ratios eventually exceed $b^2$.

For any monic reciprocal $P$ with simple roots, one can retain a nonempty set $S$ of $r$ roots closed under $\lambda\mapsto1/\bar\lambda$, even when none lies on the circle. Write $M_S=\prod_{\lambda\in S}\max(1,|\lambda|)$. Reflect only the exterior roots outside $S$ to obtain a monic polynomial $P_S$ with $|P|=(M(P)/M_S)|P_S|$ on the circle. The exponential span for the retained roots still has equal endpoint diagonals, since reversing and conjugating $`(\bar\lambda^j)_{0\le j\lt W}`$ gives a nonzero scalar times $`((1/\lambda)^j)_{0\le j\lt W}`$, the vector belonging to $1/\bar\lambda$. The trace and coefficient argument above now gives

```math
        \frac{\Delta_k(P)}{\Delta_{k-1}(P)}
         \ge \left(\frac{M(P)}{M_S}\right)^2
                        \frac{2N+1}{2N+1-r}.
```

This improves on $M(P)^2$ whenever $M_S^2<(2N+1)/(2N+1-r)$, a test that applies also to reciprocal units having only expanding and contracting conjugates.

## The plastic seed at the endpoint

Each host has at most one exterior root, counted with multiplicity. Indeed $`X^n H+s vH^*`$ has exactly one for $s=\pm1$ and $0\le v<1$, by Rouché on the unit circle. If an exterior root survives at $v=1$, it is real and positive by continuation and conjugate pairing. The host is reciprocal up to sign and is a monic unit, so its noncyclotomic part is one reciprocal irreducible factor of measure equal to that root $\tau$. To see uniqueness, each monic noncyclotomic factor must have an exterior root by Kronecker, and the reciprocal of this factor occurs in the host as well. If $1<\tau\le\rho$, its degree is at least four. A quadratic reciprocal unit with a positive root exceeding one has integer trace at least three. Hence the factor under consideration has a conjugate on the unit circle.

For $H=A$ take $t=13/10$. For $n\ge40$ we have $`t^n|A(t)|>|A^*(t)|`$ and $A(t)<0$, so the exterior root for either sign exceeds $t$. Suppose $\tau\le\rho$. On $[t,\rho]$ one has $A'\ge4$ and $`|A^*|<4`$ because $\rho<4/3$. The host equation and the mean-value theorem give

```math
       0\le\rho-\tau\lt t^{-n},\qquad \rho^2-\tau^2<3t^{-n}.
```

At $n=40$ one has $3(n+4)^2<t^n$, and this inequality persists because $(n+5)^2/(n+4)^2<t$. Since $d\le n+3$, the denominator $d^2+d-1$ is smaller than $(n+4)^2$. Inequality (1) gives $R(P)>\rho^2$ throughout this tail, including roots approaching $\rho$ from below.

Factoring both signs for $3\le n<40$ gives exactly the following accepted factors. The sign in all three cases is minus.

| Shift | Factor |
| --- | --- |
| 8 | $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ |
| 9 | $X^{10}-X^7-X^5-X^3+1$ |
| 10 | $X^{10}-X^8-X^5-X^2+1$ |

Here is an exact PARI/GP check. If $R=a/b\ge1$ with $b>0$, then $R\le\rho^2$ precisely when $a(a-b)^2\le b^3$, since $\rho^2(\rho^2-1)^2=1$ and $x(x-1)^2$ increases for $x>1$. The Gram matrix of the first $d+k$ power-basis remainder columns has determinant $\Delta_k$ by complementary minors. The last column distinguishes the two matrices being compared.

```gp
accepted(P) = {
  my(d=poldegree(P), k=d^2, C=matcompanion(P), e=vector(d,i,i==1)~);
  my(J=matid(d), G=matrix(d,d), bits=binary(d+k-1), v, a, b);
  for(i=1,#bits,
    G+=J*G*J~; J=J^2;
    if(bits[i],v=J*e;G+=v*v~;J=J*C));
  v=J*e; b=matdet(G); a=matdet(G+v*v~);
  if(b<=0 || a<b,error("Gram determinants"));
  a*(a-b)^2<=b^3
};
{
  A=x^3-x-1; B=polrecip(A); t=13/10;
  if(t^40*abs(subst(A,x,t))<=abs(subst(B,x,t)) || t^40<=3*44^2,error("tail"));
  seen=[]; hits=List();
  for(n=3,39,forstep(s=-1,1,2,
    my(rows=factor(x^n*A+s*B)[,1]);
    for(i=1,#rows,my(P=rows[i]);
      if(!poliscyclo(P) && !setsearch(seen,P),
        seen=setunion(seen,[P]); if(accepted(P),listput(hits,[n,s,P]))))));
  want=[[8,-1,x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1],
        [9,-1,x^10-x^7-x^5-x^3+1],[10,-1,x^10-x^8-x^5-x^2+1]];
  if(Vec(hits)!=want,error("plastic-seed census"));
}
```

## Why the other seeds give a finite computation

The second-smallest Pisot number is the root above one of $X^4-X^3-1$, exceeding $11/8$. At $t=4/3$, every seed $\theta\ne\rho$ thus lies above $t$. In $`|H^*(t)/H(t)|`$ each interior conjugate contributes a factor at most one, pairing complex conjugates in the product. The exterior contribution is $(t\theta-1)/(\theta-t)$, decreasing in $\theta$ and equal to $20$ at $11/8$. Since $t^{11}>20$, each host with $n\ge11$ has a real root above $4/3>\rho$. This leaves only $3\le n\le10$ for the other seeds. [Siegel's first two Pisot numbers, as stated by Jenkinson](https://webspace.maths.qmul.ac.uk/o.m.jenkinson/betamax11.pdf#page=8)

For these eight shifts, apply the effective seed enumeration below $39/20$ from the subcritical proof. The seed-size screen there uses $4/3>\rho$ and is valid at this endpoint. The integer seed $2$ is tested separately. There are finitely many individual seeds, limit seeds and one-parameter regular families. In each regular family the possible shifted outputs occur in $`X^j B+sB^*`$ with $B$ a fixed monic integral polynomial and $s=\pm1$, after stripping monomials and accounting for cyclotomic cofactors. Here $B$ denotes the fixed polynomial for this family and shift. [Seed-size screen, effective regular-family enumeration and entire-host identity](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#where-the-large-degree-tail-begins)

If $B$ has at least two exterior roots with multiplicity, isolate them away from the unit circle. On the boundaries of small isolating disks $`X^{-j}B^*`$ becomes uniformly smaller than $B$ at a computable index. Rouché excludes all larger indices because a Pisot host has at most one exterior root. The same reasoning excludes a unique negative exterior root, or a unique positive one above $\rho$, by placing its disk away from $[1,\rho]$. A nonreal exterior root necessarily has a conjugate partner. If there is no exterior root, Kronecker makes $B$ a monomial times a product of cyclotomic polynomials, and the resulting hosts give no new factor.

Suppose that $B$ has exactly one exterior root, real and positive, of modulus at most $\rho$. Its monic irreducible factor $D$ accounts for the entire nontorsion part of $B$. If $D$ has a unit-circle conjugate then $D$ is reciprocal, since $D$ and its reversal share that root. A reciprocal $D$ factors out of every outer host, leaving only monomials or cyclotomic factors. Otherwise all the other roots of $D$ lie inside the unit disk. Its exterior root is Pisot and must therefore be $\rho$. In this last case

```math
              B=X^h C A,\qquad C^*=\pm C,\qquad
              X^j B+sB^*=C\big(X^{j+h} A\pm A^*\big),
```

where $C$ is a monic cyclotomic product. The exact plastic calculation now handles every $j+h\ge3$, and there are finitely many smaller indices. This resolves the equality case in which separation by a disk outside $|X|=\rho$ cannot be used.

These operations give an effective finite superset of possible factors. Filtering occurrences within the permitted regular-seed families is effective by the same eventual-Pisot and occurrence test used in the subcritical proof. Comparing their integer Gram ratios against $\rho^2$ then gives the full polynomial. The displayed coefficient $3$ and degree $10$ refer to the plastic seed alone. For the unrestricted reciprocal determinant problem the present argument gives no degree cutoff. [Scope of the unrestricted test](one-determinant-ratio.md)
