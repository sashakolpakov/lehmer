# A gcd fiber at the exterior trace gives a positive percentage

Take an odd-degree pinned Pisot polynomial as in the [coefficient reduction](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md). Its degree, trace and constant coefficient are the same integer $m$. Its associated trace polynomial $d$ has one node $t=b+b^{-1}>2$ for a Salem number $b$, and all other nodes are simple and lie in $(-2,2)$. Write $Q$ for the monic minimal polynomial of $t$ and $s$ for its degree. Let $r$ be the numerator of the positive partial fractions in that reduction. At each node $v$ put
```math
 \rho_v=r(v)/d'(v),\qquad L(v)=\rho_v/(2-v)^2,\qquad x=t-2\in(0,1).
```
All the $L(v)$ are positive. Take $0<\eta\le1$ and count the conjugates of $t$, including $t$ itself, with $L(v)\ge\eta L(t)$. If there are $f$ of them, then
```math
            x\ \ge\ [\eta(f-1)]^{1-1/f}\,4^{1-s/f}.                \tag{1}
```
For $f=1$ the bracketed factor means one. In particular let $e=[\mathbb Q(L(t)):\mathbb Q]$. The exact fiber $L(v)=L(t)$ contains $s/e$ conjugates. Consequently
```math
                       b+b^{-1}-2\ge4^{1-e}.                       \tag{2}
```
This gives a uniform fraction for every fixed ceiling $E$ on $e$, regardless of the full index of the residue matrix, the other gcds or the input width. For example, $e\le3$ permits selecting every third site, since $b+b^{-1}\ge2+1/16$ forces $b^3>2$. The condition tests a degree inside the trace field using polynomial gcds. This degree is unbounded over all rows. Indeed (1) bounds $s$ in terms of $e$ since $x<1$, whereas the [signed Salem family with unbounded degrees](full-weighted-masks-with-no-trace-roots-in-any-field-up-to-a-growing-bound.md) has $2<t<3$ and the odd-row construction realizes each such trace. For $e=2$ the trace is itself quadratic, the full list passes the weighted test, and two sites in three have distinct sums. The uniform percentage in the large-degree complement remains open. [Classification of the quadratic case](quadratic-exterior-labels-force-quadratic-traces.md)

## The endpoint and the field norm

Use the reciprocal polynomials $D=X^{(m+1)/2}d(X+X^{-1})$ and $R=X^{(m-1)/2}r(X+X^{-1})$ of the coefficient reduction. At $X=1$, $D(1)=2A(1)\ne0$ and $R(1)=2(1-m)A(1)$. The partial fractions of $r/d$ at 2 therefore give the exact identity
```math
        xL(t)=m-1+\sum_{d(v)=0,\,v\ne t}(2-v)L(v).
```
Every summand is positive. If $f>1$, the sum of the deficits $2-v$ of the selected compact conjugates is strictly less than $x/\eta$. Their product is bounded by $(x/[\eta(f-1)])^{f-1}$ by the arithmetic-geometric mean inequality. Each unselected conjugate has deficit below four. The integer $Q(2)$ is nonzero, so
```math
      1\le |Q(2)|\le x\left(\frac{x}{\eta(f-1)}\right)^{f-1}4^{s-f}.
```
This proves (1), with the empty product when $f=1$. For (2), work in $K=\mathbb Q[t]$. Polynomial evaluation gives $L(t)\in K$. There are exactly $[K:\mathbb Q(L(t))]=s/e$ embeddings fixing its value, and their images of $t$ are precisely the equal-label fiber. Apply the same product argument to this fiber with $\eta=1$. This also shows that a rational value $L(t)$ is impossible since $x<1$. More generally, if a fixed fraction of the $s$ conjugates qualifies at any fixed $\eta>0$, (1) gives a positive trace gap, and in fact bounds $s$ itself.

To compute the fiber, let $B(Y)=(2-Y)^2d'(Y)$ and form $w=r(t)/B(t)$ in $K$. Then
```math
            f_0=\deg\gcd_{K[Y]}(Q(Y),r(Y)-wB(Y)),\qquad e=s/f_0 .
```
Equivalently, $`\mathop{\mathrm{Res}}_Y(Q,ZB-r)`$ is a nonzero rational constant times one irreducible polynomial in $Z$ raised to $f_0$. Only the conjugates of the unique exterior trace enter this gcd. For a general ceiling $E$, put $`k=\lceil\ln2/\mathop{\mathrm{arcosh}}(1+4^{1-E}/2)\rceil`$. Then $b^k\ge2$, so positions $0,k,2k,\ldots$ have distinct subset sums by the largest differing term. These selections transfer to the original marked prime prefixes under the [signed equality reduction](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix).

## An exact check

For $A=X^5-5X^4-3X^3-X^2+2X+5$ we have $Q=d=Y^3-4Y-2$ and $r=3Y^2-Y-2$. The label has degree three. The following calculation checks the endpoint identity and its minimal polynomial using only rational operations. The final test uses $b^3+b^{-3}=t^3-3t$ to verify the three-site stride at $t=33/16$.

```gp
Q=y^3-4*y-2; r=3*y^2-y-2; B=(2-y)^2*deriv(Q);
if(subst(r,y,2)/subst(Q,y,2)!=-4,error("endpoint"));
F=polresultant(Q,z*B-r,y);
if(F!=-592*z^3+12728*z^2-2084*z+50||!polisirreducible(F/content(F)),error("label degree"));
if((33/16)^3-3*(33/16)<=5/2,error("stride"));
```
