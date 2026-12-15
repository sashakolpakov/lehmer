# Testing binary growth when every dilated interval meets at most four powers

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $W=(1,x,\ldots,x^{a-1})$ and let $Y_a(x)$ count its distinct binary subset sums. A dilated interval of length $L$ has the form $`b+t\{0,1,\ldots,L-1\}`$ with $t\ne0$.

**Fix $0<\theta<2/3$, for example $3/5$.** The following two tests admit exactly the same numerical exponents $c>0$, including the endpoint if it is positive.

1. Require $Y_a(x)\ge e^{ca}$ at every such $x$ for all sufficiently large primes.
2. Require this only at those $x$ for which **every dilated interval of length $\lfloor p^\theta\rfloor$ contains at most four sites of $W$**.

One may even use the stronger restriction with intervals of length

```math
 L(p)=\left\lfloor\frac{p^{2/3}}
 {(\log p)^{2/3}(\log\log p)^{2+\varepsilon}}\right\rfloor
```

for any fixed $\varepsilon>0$. The remaining finite-group question is to prove some positive exponent in test 2.

## Why four powers are the most that can lie in a plane

Let $\alpha$ be a nontorsion reciprocal algebraic unit. Group its conjugates by equality up to multiplication by a root of unity. Suppose there are at least four classes. **A rational affine plane in $\mathbb Q(\alpha)$ contains at most four distinct powers of $\alpha$.** Even without the class assumption, a rational affine line contains at most two.

Use the two complex embeddings sending $\alpha$ to $\alpha$ and $\alpha^{-1}$. They send each power to $(u,u^{-1})$. A line meets this hyperbola in at most two points. If three powers lie in a rational affine plane, the projection maps the complexification of their plane isomorphically onto the coordinate plane, since the three projected points are noncollinear. Choose a conjugate $\beta$ outside the classes of $\alpha,\alpha^{-1}$. Evaluation at $\beta$ and at $\beta^{-1}$ now gives two affine functions of these coordinates. At the powers lying in the plane their values are

```math
         \beta^j=A u+B/u+C,\qquad
         \beta^{-j}=D u+E/u+F,\qquad u=\alpha^j.
```

If there are five such sites, multiply the product of the right sides minus one by $u^2$. The resulting polynomial of degree at most four has five distinct zeros, hence vanishes identically. A unit of the Laurent polynomial ring is a monomial, so the first reading is $c_0 u^k$ with $`k\in\{-1,0,1\}`$. Two different indices now make $\beta/\alpha^k$ torsion. This contradicts the choice of $\beta$ or its nontorsion property.

## Excluding exceptional primes simultaneously for all intervals

Fix the source $\alpha$, write $d=\deg\alpha$, $H=\log M(\alpha)$, and consider primes $X<p\le2X$ with a scalar root of its minimal polynomial. If five reduced sites lie in one interval, at least four of the corresponding native sites are affinely independent by the plane bound. Subtract the least-index site of those four and divide by its power. The remaining three differences $v_i=\alpha^{j_i}-1$ are rationally independent; their reductions lie in a common nonzero multiple of the integers in $[-L,L]$.

Put $h=\lceil4\sqrt L\rceil$. The $(h+1)^3$ combinations with digits $0,\ldots,h$ reduce into a dilated interval of at most $6hL+1$ residues. Two combinations coincide. Thus $p$ divides the nonzero integer norm of $\sum_{i=1}^3 c_i v_i$ for some $|c_i|\le h$, not all zero. In this dyad there are $O((\log\log X)^3)$ possible triples of exponent differences. The number of coefficient vectors per triple is $O(L^{3/2})$, using the maximum permitted $L$ in the dyad. Each norm has log absolute value at most $d\log(6h)+aH=O_\alpha(\log X)$, hence only $O_\alpha(1)$ prime divisors in the dyad. This excludes at most

```math
                  O_\alpha((\log\log X)^3 L^{3/2})
```

primes, simultaneously for every root and every interval. At either stated length this is $o_\alpha(X/\log X)$. The same count with two independent differences, $h\gg L$, excludes three-site intervals outside $O_\alpha((\log\log X)^2L^2)$ primes. It gives a cap of two when $\theta<1/2$. [Counting prime divisors from independent differences](the-progression-size-of-a-dense-mask-of-salem-powers.md#a-lower-bound-for-almost-every-prime)

## Retaining every failed exponent

For a native unit let $s(\alpha)=\inf_j \log Y_j(\alpha)/j$, also the limit by concatenation. The unrestricted finite test has sharp rate $`s_*=\inf_\alpha s(\alpha)`$ over nontorsion units, including its endpoint. The infimum is unchanged using reciprocal units, and $`s_*<0.18`$ from the degree-ten Salem number. Thus for every failed exponent $c$ choose a reciprocal unit with $s(\alpha)<\min(c,0.18)$. [Sharp rate, reciprocity and endpoint](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

The conjugacy classes modulo torsion all have the same size. The product of the roots in each class is itself a nontorsion unit, and its distinct conjugates are precisely the class products: each product equals the corresponding representative to the common class size times a root of unity. This unit therefore has degree equal to the class count and the same Mahler measure as $\alpha$. Inversion pairs the classes without fixed points. If there were only two classes, the quadratic unit would force $M(\alpha)\ge(1+\sqrt5)/2$. The binary bound $s(\alpha)\ge(1-M(\alpha)^{-2})/2$ would then exceed $0.30$. So the chosen source has at least four classes. [Class norm](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride) · [Binary lower bound](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

A fixed positive fraction of the primes in every sufficiently large dyad split completely in the fixed splitting field. Discard the exceptional primes just counted and those dividing a norm of $\alpha^j-1$ for $1\le j\le\lceil\log_2(2X)\rceil$. The latter product has logarithm $O_\alpha((\log X)^2)$ and loses only $O_\alpha(\log X)$ primes. At each remaining prime every scalar reduction passes the occupancy test and has $Y_a(x)\le Y_a(\alpha)<e^{ca}$ for sufficiently large $a$. This proves the stated equality of exponents.

Four sites can occur at the scale in the theorem. The quartic Salem polynomial $P=T^4-T^3-T^2-T+1$ has $(T-1)P=T^5-2T^4+2T-1$. Thus the powers at $0,1,4,5$ span an affine plane. At every sufficiently large reducing prime a single dilation puts the differences $x-1,x^4-1$ simultaneously in $[-3\sqrt p,3\sqrt p]$: partition each coordinate of the $p$ scalar multiples of this pair into $\lfloor\sqrt p\rfloor$ intervals and subtract two in the same box. The third difference is $2(x^4-1)-2(x-1)$. Hence an interval of $O(\sqrt p)$ terms contains all four, including whenever the permitted exponent exceeds $1/2$. This proves sharpness of the plane bound and its fixed-source prime application. [Quartic Salem certificate](every-small-salem-number-has-a-shift-one-seed-with-two-prescribed-initial-coefficients.md#a-quartic-at-every-positive-norm)

At the prime below the natural width is six. One interval of $3{,}528{,}422{,}235$ terms contains exactly the four sites $0,1,4,5$ in this dilation, and its length is smaller than $\sqrt p$.

```gp
p=18446744073709551629; x0=836754892542709490; z=Mod(x0,p); t=4744301636221303583;
if(!isprime(p) || znorder(z)!=p-1 || z^4-z^3-z^2-z+1!=0,error("quartic or order"));
v=vector(6,i,lift(t*(z^(i-1)-1))); L=3528422235;
if(L^2>=p || select(i->v[i+1]<L,[0,1,2,3,4,5])!=[0,1,4,5] || vecextract(v,[1,2,5,6])!=[0,1067476222,2831687339,3528422234],error("interval"));
```

## A fixed cap for progressions of higher rank

For rank $r\ge1$, $0<\theta<1$, put $t=\lfloor r/(1-\theta)\rfloor+1$ and $C=\lceil\exp((6(t+1))^{3(t+1)})\rceil$. If the source has at least $t$ distinct conjugacy classes modulo torsion, every rational affine subspace of dimension below $t$ contains at most $C$ powers. Project to one embedding from each of $t$ different classes. An affine equation for the projected subspace gives a nonzero exponential polynomial in the index with at most $t+1$ distinct bases, including the possible constant base one. No quotient of distinct bases is torsion. Evertse, Schlickewei and Schmidt's Theorem 1.2 bounds its zero set by $C$ points and arithmetic progressions altogether. An infinite progression would contradict Vandermonde independence on that progression. With at most two nonzero terms there is at most one zero directly. [Evertse, Schlickewei and Schmidt, Theorem 1.2](https://annals.math.princeton.edu/2002/155-3/p04)

For a translated rank-$`r`$ progression of **actual size** $V\le p^\theta$ containing $t$ independent differences from one anchor among its visits, the digit combinations of the differences lie in at most $(2th+1)^r$ translates of a dilate of the progression. This follows by covering each enlarged coordinate interval, and permits improper progressions. Take $h\asymp_{t,r}V^{1/(t-r)}$ with a sufficiently large constant so that $(h+1)^t>(2th+1)^rV$. The same norm count, over $O((\log\log X)^t)$ exponent lists, excludes $O_\alpha(X^{t\theta/(t-r)}(\log\log X)^t)$ primes. The exponent is strictly below one. Thus positivity of a uniform binary growth rate is equivalent to positivity when every such progression contains at most $C$ sites. Indeed, if positivity fails, take native rates tending to zero. The binary bound forces their measures to tend to one and the class norms force their stable degrees to infinity by bounded-degree finiteness. The preceding split-prime argument applies at each of these sources. The numerical-endpoint conclusion for the four-site interval test used only four classes. [Covering enlarged progression coordinates](how-many-binary-sums-a-small-progression-forces-at-every-prime.md#affine-rank-from-the-size-of-the-progression)
