# How long consecutive multiples stay in the signed even lane

For a field element $x\ne0$, let $S_s(x)$ consist of the binary sums on $1,x,\ldots,x^{s-1}$. Put $N=2m$, $D_m=S_m(x^2)-S_m(x^2)$, and define

```math
C_k(m,x)=\{r\ne0:x^j r\in D_m\text{ for }0\le j\lt k\},\qquad k\ge1.
```

For a fixed Salem number $1<\lambda\le\sqrt2$, write $H=\ln\lambda$. At every sufficiently large degree-one reduction $x$ modulo $p$, take $N=2\lfloor(\log_2p)/2\rfloor$. Uniformly in all positive integers $k$,

```math
\ln(1+|C_k(m,x)|)=(N-k)_+H+O_\lambda(\ln(2N)).
\tag{1}
```

The longest orbit segment in $D_m$ has $N+O_\lambda(\ln(2N))$ positions. If $x$ is a nonsquare, (1) holds separately for starts in each quadratic character class. Thus requiring a segment of relative length $t<1$ costs the fraction $t$ of the exponential rate. For a fixed Pisot unit in the same interval, both errors improve to $O_\lambda(1)$. In particular each sign then accounts for a positive fraction of all starts whenever their number tends to infinity.

There is also a conditional version in every signature. Suppose $\beta$ ranges through nontorsion algebraic units with $H=\ln M(\beta)\to0$, $d=[\mathbb Q(\beta):\mathbb Q]$, and $\mathbb Q(\beta^2)=\mathbb Q(\beta)$. At all degree-one reductions as above satisfying $d\ln(2N)=o(NH)$, uniformly in $k$,

```math
\ln(1+|C_k(m,x)|)=(N-k)_+H+o(NH).
\tag{2}
```

The longest segment has $(1+o(1))N$ positions. Formula (2) holds separately for each quadratic class when $x$ is a nonsquare. Such reductions can be chosen with $p\equiv1\bmod4$ and $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$ after a descent described below. The existence of a sequence with $H\to0$ remains open.

## Extending a two-position segment

In any field put $A=S_s(x^2)$ and $Y=|S_{2s}(x)|$. The map $(a,b)\mapsto b-xa$ on $A^2$ has $Y$ images since $-A$ is a translate of $A$. One fiber has at least $|A|^2/Y$ pairs. Fix one pair in it. Subtracting that pair from the others gives distinct starts $r$ with $r,xr\in D_s$, including zero. For $s\le m$, padding the signed words by zeros gives $x^{2j}D_s\subset D_m$ for $0\le j\le m-s$. Hence

```math
1+|C_k(m,x)|\ge |S_s(x^2)|^2/|S_{2s}(x)|
\quad\text{if }k\le2(m-s)+2.
\tag{3}
```

At Lehmer's degree-ten Salem number $\lambda$, the minimal polynomial has the form $E(T^2)+T O(T^2)$, where $E(u)=u^5-u^3-u^2+1$ and $O(u)=u^4-u^3-u^2-u+1$. An explicit seed is $r=O(\lambda^2)$ with $\lambda r=-E(\lambda^2)$. Its absolute norm is $9$, by the resultant of the minimal polynomial with $O(T^2)$. Thus every reducing prime $p>3$ and every $m\ge6$ give a nonzero segment with $N-10$ positions. Width six is the first possible native seed width, since a nonzero width-five seed would give a nonzero polynomial of degree at most nine vanishing at $\lambda$. [Finite bounds and Lehmer seed verifier](verify_signed_even_lane_segments.py)

For a multiplicative character $\chi$ of order $\ell$ with $\chi(x)$ primitive of that order, each start in $C_{k+\ell-1}$ can be shifted by some $x^j$, $0\le j<\ell$, to give a start of length $k$ in any specified class $\zeta$. Every resulting start has at most $\ell$ preimages. Consequently

```math
\big|C_k(m,x)\cap\chi^{-1}(\zeta)\big|\ge |C_{k+\ell-1}(m,x)|/\ell .
```

## Lifting the entire segment using adjacent steps

Assume $\beta$ is an algebraic unit, $x$ is a degree-one reduction, $N=2m$, and $N^d e^{(N-1)H}<p$. Reduction is injective on $S_m(\beta^2)-S_m(\beta^2)$. Indeed the difference of two such signed sums has coefficient absolute sum at most $2m$ and degree at most $N-2$. Its absolute norm is at most $N^d e^{(N-2)H}$, while a nonzero integral element reducing to zero has absolute norm divisible by $p$.

Write $u,v$ for the unique native lifts of two consecutive elements of a reduced segment. The polynomial for $v-\beta u$ has coefficient absolute sum at most $N$ and degree at most $N-1$. The same norm bound gives $v=\beta u$. Induction lifts the entire segment, independently of its length. The norm condition holds eventually at the stated widths in both (1) and (2).

For a nonzero native start $r$ and a conjugate $z$ of $\beta$, the two signed words representing $r$ and $\beta^{k-1}r$ give

```math
|\sigma_z(r)|\le m\max(1,|z|)^{N-k-1}.
\tag{4}
```

For $|z|>1$ use the last position of the segment, and for $|z|\le1$ use its first position. The integral norm is at least one, so a nonempty segment has $k\le N-1+d\ln(m)/H$. Enlarge the exponent on the right of (4) to $(N-k)_+$. Partition each real coordinate, and each real and imaginary part of a complex coordinate, into intervals of length $1/3$. Different algebraic integers in one cell would have all conjugate differences smaller than one. Counting cells therefore gives

```math
\ln(1+|C_k(m,x)|)\le (N-k)_+H+O(d\ln(2N)).
\tag{5}
```

## The matching lower count

Use $s=\min(m,\lfloor (N+2-k)/2\rfloor)$ for $1\le k\le N$. All lane endpoints at this width transfer exactly under the same norm condition. The embedding-box count just used also gives $\ln |S_{2s}(x)|\le (2s-1)H+O(d\ln(2s))$.

For $1<y=\lambda^2\le2$, consecutive values of $S_s(y)$ in the real embedding differ by at most one. To see this, adjoining the next bit takes the union with a translate by $y^s$, and $y^s\le1+\sum_{j<s}y^j$. Induction starting from $`\{0,1\}`$ proves the gap bound. Its interval has length at least $y^{s-1}$, giving $\ln |S_s(\lambda^2)|\ge(2s-2)H$. Substitution in (3) proves (1), including $k>N$ by (5). For fixed $\lambda$, some fixed width $s$ gives $|S_s(\lambda^2)|^2/|S_{2s}(\lambda)|>1$. Padding at that one width gives a segment with at least $N-O_\lambda(1)$ positions.

For a fixed Pisot unit $\lambda$ in the same range, the real gap argument is identical. All conjugates have modulus different from one, so each finite geometric sum of their absolute powers is at most a constant depending on $\lambda$ times its largest term. This replaces $m$ in (4) and the coordinate factors in both support bounds by constants. The integral norm and the cell counts give the asserted $O_\lambda(1)$ errors.

For the moving units let $\rho_s$ be the probability that two independent fair lane words agree. The scalar estimate at the unit $\beta^2$, whose logarithmic Mahler measure is $2H$, and Cauchy–Schwarz give absolute $c,C>0$ such that, for sufficiently small $H$,

```math
\ln |S_s(\beta^2)|\ge-\ln \rho_s\ge2sH(1-Ce^{-c/H}).
```

This holds at every width. Thus (3) and (5) give (2) with an error $O(NH e^{-c/H}+d\ln(2N))$ independent of $k$. To get the longest segment choose $s=o(N)$ with $sH/(d\ln(2N))\to\infty$, possible by hypothesis. The right side of (3) then exceeds one, and padding gives the claimed length. The character bound after (3) gives the separate counts in each prescribed class, with a one-position shift for the quadratic character. [Scalar collision estimate, equation (3)](the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

## Fair difference mass on each character class

Let $v(r)$ be the probability that two independent fair words in the even lane differ by $r$, put $\rho=v(0)$ and $Y=|S_N(x)|$. Cauchy–Schwarz gives $v(r)\le\rho$. Let $L=k+\ell-1$. Take $L$ independent fair lane endpoints $a_0,\ldots,a_{L-1}$ and their vector of $L-1$ successive contrasts $a_{j+1}-xa_j$. This vector has at most $Y^{L-1}$ possible values. The probability that an independent copy agrees is therefore at least $Y^{-(L-1)}$. Equality of all contrasts means that the independent endpoint differences are exactly $r,xr,\ldots,x^{L-1}r$ for some $r$. Subtracting the contribution at $r=0$ gives

```math
\sum_{r\in C_L}\prod_{j=0}^{L-1}v(x^jr)\ge Y^{-(L-1)}-\rho^L.
```

For each summand retain its factor at the first position of a specified character class $\zeta$ and bound the other $L-1$ factors by $\rho$. At most $\ell$ original starts give the same retained position. It belongs to $C_k$, so

```math
\sum_{\substack{r\in C_k\\ \chi(r)=\zeta}}v(r)
\ \ge\ \frac{(Y\rho)^{-(L-1)}-\rho}{\ell}.
\tag{6}
```

For the sequence in (2), $\ln(Y\rho)\le O(NH e^{-c/H}+d\ln(2N))$ and $\rho\le e^{-(1-o(1))NH}$. Thus if $L(e^{-c/H}+d\ln(2N)/(NH))\to0$, every class has fair lane-difference probability at least $\exp[-o(NH)]$ on its starts. The proof holds at each reducing prime satisfying the hypotheses.

## Quadratic classes at primes where minus one is a square

Lehmer's fixed Salem number already gives positive-density primes with nonsquare $x$ and $p\equiv1\bmod4$. For its polynomial $P(T)=E(T^2)+T O(T^2)$, one has $P(74)=0$, $P'(74)=36$, and $74^{44}=-1$ modulo $89$. The simple root lifts to $\mathbb Q_{89}$, which contains $i$, and its reduction is a nonsquare. Thus $\lambda$ is nonsquare in $K(i)$ for $K=\mathbb Q(\lambda)$. The Frobenius argument below applies directly to this fixed example.

Under failure of Lehmer's conjecture, start from a unit $\beta$ of arbitrarily small positive log Mahler measure whose every positive power generates $K=\mathbb Q(\beta)$. Whenever $\gamma^2=\pm\beta$ for $\gamma\in K$, replace $\beta$ by $\gamma$. The new unit and all its positive powers still generate $K$, since $\gamma^{2j}=\pm\beta^j$. Its logarithmic Mahler measure is halved by the height formula. The descent stops because bounded degree and bounded Mahler measure allow only finitely many minimal polynomials, by their coefficient bounds. At termination both $\beta$ and $-\beta$ are nonsquares in $K$. In particular $\beta$ is a nonsquare in $K(i)$. If $i\notin K$ and $(a+bi)^2=\beta$ with $a,b\in K$, then $2ab=0$, contradicting this terminal condition. [Power-field descent preserving Mahler measure](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion)

In the normal closure of $K(i,\sqrt\beta)$ over $\mathbb Q$, take an element fixing $K(i)$ and reversing $\sqrt\beta$. Chebotarev gives a positive density of rational primes whose Frobenius admits that representative. Away from finitely many ramified or exceptional primes, the corresponding reduction has $p\equiv1\bmod4$ and $\beta\bmod p=x$ nonsquare. Among these primes the order condition costs density zero. Indeed the logarithm of the product of the absolute norms of $\beta^j-1$ through $j\le(2X)^{1/3}$ is $O_\beta(X^{2/3})$ by the archimedean bounds. Every prime in $[X,2X]$ with a reduction of order at most $p^{1/3}$ divides this product. Taking the widths sufficiently large for each successive unit supplies the sequence in (2) under failure. [Chebotarev density theorem](https://www.jmilne.org/math/CourseNotes/ANT210.pdf#page=129)
