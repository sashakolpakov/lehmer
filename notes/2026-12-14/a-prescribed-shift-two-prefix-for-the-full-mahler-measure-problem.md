# A prescribed shift-two prefix for the full Mahler-measure problem

Fix any finite list of integers beginning with one. In the shift-two polynomial $`z^2P-P^*`$ one may require $P$ to be monic and irreducible, to have constant coefficient $-1$ and no root on the unit circle, and to have exactly that list as the initial Taylor coefficients of $`-P/P^*`$. Even with these requirements, the infimum of the nontrivial Mahler measures of the **whole quotients** $`(z^2P-P^*)/(z-1)`$ is the full Lehmer infimum. One may require the quotient to be irreducible and every unit-circle crossing to be positive. Here $`P^*(z)=z^{\deg P}P(1/z)`$.

The list can grow with the degree. For example, prescribe the first $F(\deg P)$ coefficients of $(1-2z)^{-1}$, for **any** integer-valued $F(n)=o(n)$ tending to infinity. The conclusion about the infimum is unchanged. The earlier 60,000,000-coefficient cutoff uses the hypothesis that the seed is Pisot. The number of expanding roots is essential in extending that calculation to the general problem. [Pisot cutoff](a-finite-prefix-cutoff-for-all-pisot-shifts-of-order-two.md)

## How many coefficients can be prescribed without changing an output

Let $S$ be any squarefree monic reciprocal integer polynomial of degree $2D$, with $S(1)S(-1)\ne0$. Write $e$ for its number of roots strictly outside the unit circle. Take $N\ge1$ with $e\ge N+2$ and choose $F_0\in\mathbb Z[z]$ with $F_0(0)=1$. There are infinitely many monic irreducible $P$ of degree $2D-1$, all with constant coefficient $-1$, such that

~~~math
 z^2P-P^*=(z-1)S,\qquad
       -P/P^*\equiv F_0\pmod{z^N}.
~~~

Each chosen $P$ has precisely $e$ exterior roots, zero circle roots, and $`\gcd(P,P^*)=1`$. When $S$ already has sufficiently many expanding roots, these identities use the original $S$ directly.

Put $H=(z-1)S$, $h=2D+1$ and $L=N+1$. Write $V^{\dagger}=z^hV(1/z)$. First solve $V-V^{\dagger}=H$ in integers with the initial coefficients

~~~math
                  V\equiv H\frac{z^2F_0}{1+z^2F_0}\pmod{z^{L+1}} .
~~~

For $0\le i\le D$ choose $V_i$ as prescribed through $L$ and arbitrarily above it. Set $V_{h-i}=V_i-H_i$. These are disjoint pairs and $H^{\dagger}=-H$. The resulting polynomial $V_{\rm init}$ has leading coefficient one, constant and linear coefficients zero, and quadratic coefficient $-1$. Put $P_0=V_{\rm init}/z^2$. Then $`P_0^*=V_{\rm init}-H`$. Since $H(0)=-1$, the initial congruence gives $`-P_0/P_0^*\equiv F_0\pmod{z^N}`$. It gives the same congruence for every subsequent choice of $V$ with those initial coefficients.

Use the perturbations

~~~math
 V=V_{\rm init}+mW,\qquad W=z^D(1+z)B(z+z^{-1}),\qquad
          \deg B\le D-L-1 .
~~~

Here $W=W^{\dagger}$ and its first possible term has degree $L+1$. We will choose an integral $B$ and take positive integers $m$. For a zero $\zeta$ of $H$ on the unit circle impose the real strict inequality $W(\zeta)/(\zeta H'(\zeta))>0$. To verify feasibility, write $S=z^Dp(z+z^{-1})$. At $\zeta=1$ the quotient is $2B(2)/p(2)$. At every other circle root put $t=\zeta+\zeta^{-1}$. Direct differentiation gives

~~~math
             \frac{W(\zeta)}{\zeta H'(\zeta)}
                       =\frac{B(t)}{(t-2)p'(t)} .
~~~

There are $D-e$ distinct compact trace values in $(-2,2)$, one per inverse pair. Interpolating arbitrary prescribed signs at them and at $2$ requires degree at most $D-e$, which is available since $e\ge L+1$. The inequalities define a nonempty open set in real coefficient space. We may also insist that $B$ be nonzero at the traces of all roots of $P_0$ and at the traces of the noncompact roots of $H$. Each forbidden zero gives a proper real linear subspace. Take a rational point satisfying all these conditions and clear its denominators by a positive integer.

Put $P=P_0+mW/z^2$. We have $P_0(0)=-1$. Also $2V_{\rm init}(-1)=H(-1)\ne0$ because $h$ is odd. Hence $P_0$ and $W/z^2$ are coprime. Their pencil is irreducible over $\mathbb Q(m)$ as a polynomial in $z$. Indeed it is a primitive linear polynomial in $m$ over $\mathbb Q[z]$, and it is monic in $z$. Hilbert's irreducibility theorem gives arbitrarily large positive integers $m$ at which $P$ is irreducible. For sufficiently large $m$ all the circle inequalities hold with $V$ in place of $W$. Avoiding finitely many further values of $m$ ensures $V$ is nonzero at every other root of $H$. This excludes common zeros of $P$ and $`P^*`$ and in particular excludes circle roots of $P$. All the searches are effective for specified input polynomials, by real algebraic sign tests and exact factorization, with termination given by the existence arguments. [Integral specializations in Hilbert's irreducibility theorem](https://davidzywina.github.io/papers/Quantitative-HIT.pdf#page=1)

Finally $`\phi=-V/P^*`$ has modulus one on the circle. Its preimages of $-1$ there are exactly the simple circle roots of $H$. Their angular derivatives are $\zeta\phi'(\zeta)/\phi(\zeta)=\zeta H'(\zeta)/V(\zeta)>0$, so each contributes one to the winding number. There are $h-2e$ such points. If $P$ has $e_P$ exterior roots, the argument principle gives winding number $h-2e_P$. Thus $e_P=e$.

## Preserving both Mahler measure and a degree-indexed determinant

Take any nontorsion reciprocal monic irreducible unit polynomial $R$ of degree $d$ and set $S=R(z^r)$. Its $e=r e_R$ exterior roots are counted with multiplicity one, where $e_R\ge1$ is the exterior count of $R$. Its Mahler measure equals $M(R)$ exactly. For every sufficiently large prime $r$ this $S$ is itself irreducible. Indeed fix a root $\alpha$ of $R$ and $K=\mathbb Q(\alpha)$. An $`r`$th root of $\alpha$ in $K$ would be integral with bounded degree and bounded conjugates, independently of $r$. There are only finitely many such elements, and a fixed element can work for at most one $r$ since $\alpha$ is nontorsion. For all other primes $r$, a proper monic factor of $T^r-\alpha$ over $K$ of degree $s$ would give $b\in K$ with $b^r=\alpha^s$, by multiplying its roots. Since $1\le s<r$, Bézout gives an $`r`$th root of $\alpha$ in $K$, a contradiction. The tower law proves the assertion about $S$.

The preceding theorem now applies to $S$ with every $N\le re_R-2$. In particular $N=F(rd-1)$ works for all large prime $r$ whenever $F(n)=o(n)$. One can even prescribe a different list of that length at each degree, always beginning with one. This realizes the exact measure of every reciprocal source, independently of its signature. Nonreciprocal irreducibles have measure at least the plastic number, whereas Lehmer's degree-ten reciprocal example lies below $1.18$. This proves the infimum statement for the unrestricted problem. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Degree-ten example](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

There is an exact identity for the finite determinants. Let $\Delta_k(R)$ be the Gram determinant of the coefficient vectors of $R,zR,\ldots,z^{k-1}R$, with $\Delta_0=1$. For $S=R(z^r)$ group the vectors of its shifted multiples by their shift index modulo $r$. The groups occupy disjoint coefficient positions. Within each group, removing the gaps gives precisely the Gram matrix for $R$ at the length of that group. The $`k`$th vector therefore gives

~~~math
    \frac{\Delta_k(S)}{\Delta_{k-1}(S)}
      =\frac{\Delta_{\lceil k/r\rceil}(R)}
                  {\Delta_{\lceil k/r\rceil-1}(R)} .
~~~

At $k=(rd)^2$ the index on the right is $rd^2$. As $r$ grows the ratio tends to $M(R)^2$ by the single-factor determinant estimate. For any fixed threshold strictly above $M(R)^2$, the ratio therefore lies below that threshold at all sufficiently large prime strides $r$. The outputs at $r>1$ have root-of-unity quotients between distinct roots. The original degree test removes such repetitions, so its primitive degree tail still requires a separate bound. [Determinant estimate and primitive degree test](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

At a root $\beta$ with $\beta^r=\alpha$ and $R(z^r)$ irreducible, the $r$ additive sets of binary sums in different exponent classes add with unique decomposition over $K$, by the linear independence of $1,\ldots,\beta^{r-1}$. This also gives a prime-field test with the complete exponent of ordinary binary subset sums. The prime stride can grow as a prescribed function of the observed width. [Finite cyclic group statement and proof](testing-binary-growth-on-one-growing-prime-stride.md)

## An exact example with five expanding roots

Use $R=z^4-z^3-z^2-z+1$, $r=5$ and $N=3$. The following PARI/GP calculation verifies irreducibility of the degree-19 seed and of its degree-20 output, the normalized prefix $1,2,4$, and absence of common factors. Twelve Graeffe squarings give strict domination by the coefficient at degree 14, certifying fourteen interior and five exterior seed roots by Rouché. The next normalized coefficient is 207.

~~~gp
R = x^4 - x^3 - x^2 - x + 1;
S = subst(R,x,x^5);
P0 = x^19 - x^18 - x^17 - x^16 - x^15 - x^14 + x^13 - x^9 - x^2 - x - 1;
B = -(2*x+3)*(2*x+1)*(x-1)*(5*x-8)*(10*x-19);
P = P0 + x^8*(1+x)*subst(B,x,x+1/x);
rev(P) = Polrev(Vec(P));
if(!polisirreducible(P) || !polisirreducible(S),error("factorization"));
if(x^2*P-rev(P)!=(x-1)*S || gcd(P,rev(P))!=1,error("shift identity"));
f = -P/rev(P) + O(x^4);
if(Vec(f)!=[1,2,4,207],error("Taylor coefficients"));
Y = P;
for(k=1,12,evenpart=sum(i=0,9,polcoef(Y,2*i)*x^i); oddpart=sum(i=0,9,polcoef(Y,2*i+1)*x^i); Y=evenpart^2-x*oddpart^2);
if(2*abs(polcoef(Y,14))<=sum(i=0,19,abs(polcoef(Y,i))),error("root count"));
~~~
