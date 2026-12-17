# Covering a prime cycle with ordinary words at conjugate multipliers

Write $`S_m(x)=\{\sum_{j=0}^{m-1}b_j x^j:b_j\in\{0,1\}\}`$. Suppose there is a sequence of nontorsion reciprocal algebraic units with $H=\log M(u)\to0$ such that no quotient of distinct conjugates is a root of unity. Denote the degree by $d$ and put

~~~math
                         k=\left\lceil\frac{\ln 2}{H}\right\rceil+1 .
~~~

**Theorem.** Fix any sufficiently late unit in this sequence and its splitting field $F$. Choose one representative of each inverse pair of conjugates. Fix any positive function $\omega(m)\to\infty$. At every sufficiently large width $m$, put $X=2^{m-1}$. Except for $o_u(X/\ln X)$ primes among the completely split primes $X<p\le 2X$, the following conclusions hold at every place over $p$. Write $x_i$ for the reductions of the representatives.

1. For every group $I$ of $k$ representatives, the ordinary unweighted sumset $A_I=\sum_{i\in I}S_m(x_i)$ has size $|A_I|\gg_u p/(m\omega(m))$.
2. For every three disjoint such groups $I,J,L$, the exact equality $A_I+v A_J+A_L=\mathbb F_p$ holds for all but $O_u((m\omega(m))^3)$ nonzero residues $v$. With $\omega(m)=\ln(2m)$ one may take $1\le v\le m^4$. In fact a single such integer, depending on the width, works simultaneously for every choice of groups and places at all but $o_u(X/\ln X)$ completely split primes in the dyad.
3. Each individual multiplier has the same binary equality partition as $u$ at this width, and $|S_m(x_i)|\le(1+2m)^d e^{mH}$. For any prescribed $\epsilon(m)>0$ tending to zero one may also require all their multiplicative orders to exceed $p^{1/2+\epsilon(m)}$ after excluding another $o_u(X/\ln X)$ primes.

There are asymptotically $X/([F:\mathbb Q]\ln X)$ completely split primes in the dyad by the prime ideal theorem for $F$. The source stays fixed as $m$ grows. The counting threshold for conclusion 1 with $\omega(m)=\ln(2m)$ is at least $\lceil\ln(2)/H\rceil$ words, since $h$ individual supports have product size at most $(1+2m)^{dh}e^{mhH}$. The theorem uses just one more word. Each mixed sum permits an independent binary word at each multiplier. The theorem gives no absolute positive growth rate for a single multiplier as $H\to0$. [Power-stable descent](../2026-12-12/a-dissociated-product-of-two-conjugate-slow-multipliers.md#the-finite-cyclic-test)

## The dimension lost when adding conjugate fields

Let $K_i=\mathbb Q(u_i)$, $D=[F:\mathbb Q]$, and $N_{ij}=[K_i K_j:K_i]$. These relative degrees are symmetric since all $K_i$ have degree $d$. Two selected representatives are multiplicatively independent. Indeed, their vectors $(\log|\sigma u_i|)_{\sigma\in\mathrm{Gal}(F/\mathbb Q)}$ have the same nonzero Euclidean norm. Dependence would make the vectors equal or opposite. Kronecker's theorem would make $u_i/u_j$ or $u_i u_j$ torsion. Since $u_j^{-1}$ is a conjugate and the representatives are in distinct inverse pairs, both alternatives contradict the hypothesis. Consequently the same lower bound holds for **each** pair:

~~~math
             N_{ij}\ge N:=\min_{a\ne b}N_{ab}
                 \gg \frac{d}{H^2(\ln(3d))^{26}} .
~~~

This follows from Pontreau's product-of-heights estimate applied to a point of degree $dN_{ij}\le d^2$, both of whose coordinates have absolute height $H/d$. As $H\to0$, bounded-degree finiteness gives $d\to\infty$. Also $N\le d$ gives $1/H\ll (\ln(3d))^{13}$, so $3k\le d/2$ eventually. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) · [Application to each pair](../2026-12-12/a-dissociated-product-of-two-conjugate-slow-multipliers.md#when-every-independent-pair-works)

Fix $I$ and let $r$ be the rational kernel dimension of the addition map $\bigoplus_{i\in I}K_i\to F$. After tensoring with $\mathbb C$, the column for an embedding of $K_i$ is the indicator of the $D/d$ embeddings of $F$ extending it. Normalize each such indicator to Euclidean norm one. The resulting Gram matrix $G$ has identity diagonal blocks. In its $i,j$ block each nonzero entry is $1/N_{ij}$, since compatible embeddings have exactly $D/(dN_{ij})$ joint extensions. The row sums of this block are one. Thus

~~~math
      \mathop{\mathrm{tr}}G=kd,\qquad
      \mathop{\mathrm{tr}}(G^2)
         =kd+\sum_{i\in I}\sum_{j\in I\setminus\{i\}}\frac{d}{N_{ij}}
         \le kd\left(1+\frac{k-1}{N}\right).
~~~

Cauchy–Schwarz on the nonzero eigenvalues gives $`\mathop{\mathrm{rank}}G\ge(\mathop{\mathrm{tr}}G)^2/\mathop{\mathrm{tr}}(G^2)`$. Since this rank equals the rank of addition,

~~~math
                               r\le\frac{kd(k-1)}{N+k-1}.                 \tag{1}
~~~

## From dimension to the number of native collisions

Call $Y_m=|S_m(u)|$, the same for all conjugates. Choose endpoints independently and uniformly from the $k$ distinct-value sets $S_m(u_i)$. To bound a fiber of their sum, use the product of the real embedding spaces of $K_i$, with norm given by the largest coordinate modulus after dividing coordinate $\tau$ in block $i$ by $\max(1,|\tau u_i|)^{m-1}$. Every tuple has norm at most $m$. Two different tuples are at distance at least $\delta=\exp(-(m-1)H/d)$. In a differing block the coordinate differences before scaling are conjugates of a nonzero algebraic integer, with product of moduli at least one, and the product of the scale factors is $\exp((m-1)H)$. Complex embeddings count with both members of the pair.

A fiber lies in a real affine space of dimension $r$. Balls of radius $\delta/2$ in its induced norm centered at distinct tuples have disjoint interiors. All these balls lie in the ball of radius $2m+\delta/2$ about any one tuple in the fiber. Thus the largest fiber is at most $(1+4m/\delta)^r$. The collision probability $q_m$ of two independent mixed sums is at most the maximum point probability, hence

~~~math
            q_m\le (1+4m e^{(m-1)H/d})^r/Y_m^k .                       \tag{2}
~~~

The native ordinary support bound at every width gives $\ln Y_m\ge mH(1-Ce^{-c/H})$ for absolute $c,C>0$ and small $H$. By (1), $rH/d\ll k^2H/N\ll H(\ln(3d))^{26}/d=o(H)$ along the source sequence. Meanwhile $kH\ge\ln2+H$ and $kHCe^{-c/H}=o(H)$. Therefore, for each sufficiently late fixed source, (2) gives $q_m=o(2^{-m})$ as $m\to\infty$. The exponent has margin at least $H/2$ for all sufficiently late sources, before the $O_u(\ln m)$ packing term. [All-width ordinary support bound with exponential error](../2026-12-15/a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate)

## Reduction of the mixed collision probability

For two tuples giving different native mixed sums, their difference $w$ is a nonzero algebraic integer in $F$. Its absolute norm has log size $O_u(m)$ uniformly in the tuples, since at every embedding the modulus of $w$ is at most $2km\max_i(1,|u_i|,|u_i|^{-1})^{m-1}$, with the maximum here taken over all conjugates. Consequently there are $O_u(1)$ rational primes in $(X,2X]$ at which these two sums agree at even one place of $F$. Averaging over the two tuples bounds by $O_u(1)$ the sum over these primes of the excess over $q_m$ of the largest reduced collision probability over places. The number of choices of $I$ is fixed with the source, so the same bound applies after maximizing over groups.

By Markov's inequality, at most $O_u(X/(m\omega(m)))$ primes have an excess above $m\omega(m)/X$. The reciprocal collision probability bounds the size of the reduced support from below by Cauchy–Schwarz. This proves conclusion 1 simultaneously at all places. For an individual block, any unequal endpoints have nonzero difference of absolute norm in $K_i$ at most $m^d e^{(m-1)H}<p$ for all sufficiently large $m$, since $H<\ln2$. Thus every individual binary equality partition is preserved. The usual embedding packing bound gives the claimed individual upper bound (equivalently, pack unit-separated points in the anisotropic embedding box). The order estimate applies to the fixed field and each of the finitely many conjugates. [Individual support, prime order estimate and shifted-prime divisor bound](on-slow-multipliers-with-nearly-full-digit-boxes-at-scattered-positions.md#prime-selection)

## A common small dilation for exact coverage

Write $A=A_I$, $B=A_J$, $C=A_L$, and $`R_v(t)=|\{(a,b)\in A\times B:a+vb=t\}|`$. Counting a pair of representations with both coordinates different gives exactly one nonzero slope, while identical pairs occur at every slope. Hence

~~~math
   \sum_{v\ne0}\sum_{t\in\mathbb F_p}
        \left(R_v(t)-\frac{|A||B|}{p}\right)^2
       =p|A||B|\left(1-\frac{|A|}{p}\right)
                 \left(1-\frac{|B|}{p}\right).
~~~

If $A+vB+C$ misses $t$, then $R_v$ vanishes on $t-C$. Each bad slope therefore costs at least $|C|(|A||B|/p)^2$ in this identity. The number of bad slopes is at most $p^3/(|A||B||C|)$, as required. For $\omega(m)=\ln(2m)$ this is $o(m^4)$, uniformly in groups and primes for the fixed source. The number of places and group triples per prime is bounded in terms of $u$. Averaging the bad incidences over the integers $1\le v\le m^4<p$ selects one integer which fails for any group or place at only $o_u(X/\ln X)$ remaining split primes.
