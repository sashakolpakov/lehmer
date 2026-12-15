# A boundary moment of the largest degree allowed by one new digit layer

For a prime $p$, put $n=\lceil\log_2p\rceil$ and take $x$ of multiplicative order at least $n$. Let $A$ be the binary subset sums of $1,x,\ldots,x^{n-1}$ in the field. The set $tA$ uses digits from zero through $t$, and $0A$ consists of zero. At a positive integer $m$, consider primes and caps for which $|tA|/p\to0$ and the single increment $|tA|-|(t-1)A|$ is at most $\binom{t+m-1}{t}$. Let $D_m$ be the largest degree of a fixed monic irreducible integer polynomial with a root $x$ occurring along an infinite sequence of these eligible primes. Give an empty list degree zero.

The single-layer theorem identifies the list exactly. It consists of the minimal polynomials of nontorsion units with degree $d$ and measure $M$ satisfying $d/m+\log_2 M<1$. Each $D_m$ can therefore be computed by enumerating degrees $d<m$ with integer coefficients bounded at index $i$ by $2\binom di$, using exact algebraic comparisons. [Single-layer catalogue and its strict boundary](how-many-new-residues-one-digit-layer-can-add-at-a-sparse-cap.md)

Define the integer sequence and its power series by

~~~math
 c_j=D_{2^{j+1}}-2D_{2^j},\qquad
 G(z)=\sum_{j\ge0}c_jz^j.
~~~

All the coefficients are nonnegative. The series converges at $1/2$ and satisfies the exact identity

~~~math
        1-\tfrac12 G(1/2)=\log_2 M_*,
        \qquad M_*=\inf_{\alpha}\,M(\alpha),                            \tag{1}
~~~

where $\alpha$ ranges over the nontorsion algebraic units. The golden ratio has measure below two. In particular the right side is less than one. The following boundary condition on the increases $c_j$ would give an effective finite calculation of a uniform positive margin. For $j\ge0$ let

~~~math
 v_i=\frac{i^2}{\lceil\log_2(i+1)\rceil^4},\quad
 W_j=\sum_{i=2}^{j}v_i,\quad
 U=\sum_{j\ge0} W_j\,\frac{c_j}{2^{j+1}},                              \tag{2}
~~~

with an empty sum interpreted as zero. **Any proved finite upper bound on $U$ yields an explicit positive lower bound for $`\log_2 M_*`$.** The weights have order $j^3/(\log j)^4$. In particular finiteness of the third derivative of $G$ as the radius increases to $1/2$ also suffices. The unrestricted bound (2) is open.

## Exact propagation across degrees

If some unit of degree $d$ qualifies at $m$, choose a nontorsion unit $\alpha$ of least measure of that **exact degree**. The minimum exists by the finite coefficient boxes at this measure. Neither $\alpha$ nor $-\alpha$ can be a prime power in $K=\mathbb Q(\alpha)$: if $\pm\alpha=\beta^q$ for prime $q$, then $\mathbb Q(\beta)=K$, $\beta$ is an algebraic unit, and $M(\beta)=M(\alpha)^{1/q}<M(\alpha)$. Also $\alpha=-4\gamma^4$ would make $-\alpha$ a square. The binomial irreducibility criterion therefore gives $[K(\alpha^{1/k}):K]=k$ for **every** integer $k\ge1$. Its degree over the rationals is $kd$ and its measure remains $M(\alpha)$, by taking all $k$ roots of each conjugate. Thus $D_{km}\ge kD_m$. This argument uses irreducibility in the single-layer catalogue, which permits roots with torsion quotients. [Binomial and composition criteria, Theorems 8.1–8.2](https://arxiv.org/pdf/0904.3057#page=27)

Consequently $f_j=1-D_{2^j}/2^j$ decreases, and $f_j-f_{j+1}=c_j/2^{j+1}$. Its limit is $`\delta=\log_2 M_*`$. Indeed the list formula gives $f_j\ge\delta$. Conversely for a nontorsion unit of degree $d$ and measure $M<2$, minimize the measure at its degree as above. Put $\sigma=1-\log_2 M$. At $m$ the catalogue contains a degree at least $m\sigma-d$: use the largest nonnegative multiple of $d$ strictly below $m\sigma$, interpreting zero as the empty lower bound. Sending $m$ to infinity and taking the infimum over units proves the limit. Since $D_1=0$, telescoping proves (1).

## How a moment bound produces a last finite calculation

There is an absolute constant $c>0$ such that, for every sufficiently large $j$,

~~~math
                      f_j\ge c\,\frac{(\log j)^3}{j^3}.                 \tag{3}
~~~

If $D_{2^j}<2^{j-1}$ this follows from $f_j>1/2$. Otherwise a unit realizing $d=D_{2^j}$ has $d\ge2^{j-1}$ and $f_j>\log_2 M$. Voutier's explicit height bound gives $\log M>\tfrac14(\log\log d/\log d)^3$ in this range. For large $j$ use $\log d\le j\log2$ and $\log\log d\ge\log((j-1)\log2)$. This proves (3) without assuming a gap. [Voutier, Theorem on page 3](https://arxiv.org/pdf/1211.3110#page=3)

For every $J\ge2$, nonnegativity and telescoping give

~~~math
 \sum_{i=2}^{J}v_i(f_i-\delta)
 \le\sum_{j\ge0}W_j(f_j-f_{j+1})=U.
~~~

Moreover $\sum_i v_i f_i$ diverges by (3), since its late terms are bounded below by a positive constant times $1/(i\log i)$. Given any certified finite $U_0\ge U$, evaluate the finite catalogues successively and stop at the first $J$ for which $\sum_{i=2}^{J}v_i f_i>U_0$. This search terminates. The rational number

~~~math
             \frac{\sum_{i=2}^{J} v_i f_i-U_0}{W_J}
                 \ \le\ \log_2 M_*                                    \tag{4}
~~~

is then strictly positive when $U_0$ is rational. A rational upper enclosure of any certified real bound works as well. The last catalogue required has $m=2^J$. If the gap fails, (2) diverges for the actual cyclic counts.

The weighting is sharp given only dyadic propagation and (3). To see the limitation of those two inputs, let $s_j=(1+\log(j+2))^3/(j+2)^3$ and form the model $F_j=2^{-j}\lceil2^j s_j\rceil$. It decreases, is positive, tends to zero, and obeys (3) for a constant $c>0$. Indeed $s_j$ decreases and $\lceil 2u\rceil\le2\lceil u\rceil$. Its corresponding increments $2^{j+1}(F_j-F_{j+1})$ are nonnegative integers. By the mean value theorem and dyadic rounding, $F_j-F_{j+1}=O((\log j)^3/j^4+2^{-j})$ for $j\ge2$. For every $\epsilon>0$ the sum of these drops with weights $j^3/(\log(j+2))^{4+\epsilon}$ converges. Therefore finiteness at that lighter weight alone does not force a positive limit from these properties. An upper estimate for (2) must use more information about the cyclic counts or their arithmetic catalogue.

## Five exact coefficients and a numerical target

For the unrestricted series the values through the fifth doubling are

~~~math
 \begin{array}{c|rrrrrr}
 m &1&2&4&8&16&32
 \\ D_m &0&0&0&4&10&22 .
 \end{array}
~~~

Thus $G(z)=4z^2+2z^3+2z^4+O(z^5)$. For $m\le4$ the initial single-layer census applies. At $m=8$ the polynomial $X^4-X^3-1$ qualifies. Its positive root lies between $4/3$ and $7/5$ and its negative root lies between $-1$ and $-3/4$, by substitution. These are its only real roots by differentiation. The complex pair has modulus less than one by the constant term, since the product of the two real root magnitudes exceeds one. The monic unit polynomial is irreducible, since a factor containing only roots of modulus less than one would have nonzero integer constant term of modulus less than one. The fifth degree requires measure below $2^{3/8}$, which is smaller than the nonreciprocal lower bound. Degrees six and seven require measure below $2^{1/4}$, excluded by the degree-nine census. [Small-degree census](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#every-minimizer-is-reciprocal-from-width-236)

At $m=16$ Lehmer's degree-ten polynomial qualifies. Degree eleven is excluded by the nonreciprocal bound and degrees thirteen through fifteen would require measure below Lehmer's number $\tau$. At $m=32$ the degree-22 polynomial of measure below $1.206$ in Table 1 qualifies. The odd degree 23 is excluded by the nonreciprocal bound, and degrees 25 through 31 would require measure below $\tau$. The remaining degrees 12 and 24 at their respective scales both require measure below $2^{1/4}$. The primitive minima in those degrees exceed $1.21$. A polynomial of the form $B(X^k)$ with $k>1$ would have the same measure as $B$, whose degree divides 12 or 24 properly. The degree-nine census excludes degrees through eight and the only further divisor is 12, already covered. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Substitution gives $\sum_{i=2}^5v_i f_i=1819/2592$ and $W_5=1709/1296$. Hence the specific inequality $U\le2/3$ would already give

~~~math
                          \log_2 M_*\ge 91/3418 .
~~~

At this bound the five coefficients above suffice in (4).

## An infinite class with a proved moment bound

Restrict the catalogue throughout to units of stable degree at most 55, where stable degree means the least degree of any positive power. This includes unbounded ordinary degrees. Its minimum measure is $\tau=1.176280818\ldots$ and all the substitutions of Lehmer's degree-ten polynomial are irreducible and have stable degree ten. The dyadic propagation argument still applies to this class: taking a radical preserves stable degree, since two units whose positive powers agree have the same stable degree. Indeed the minimum over all powers is attained on every multiple of an attaining index, so passing to a positive power preserves it. [Complete small-measure classification at stable degree 55](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

Write $\delta_{55}=\log_2\tau$. At every $j$, the restricted $f_j$ satisfies $0\le f_j-\delta_{55}\le10/2^j$, by taking the largest multiple of ten strictly below $2^j(1-\delta_{55})$. The unrestricted prefix through $m=32$ carries over unchanged. Since $\delta_{55}>23/100$, the complete restricted moment satisfies

~~~math
 \begin{aligned}
 U_{55}
 &=\sum_{i\ge2}v_i(f_i-\delta_{55})
 \\ &\le \frac{1819}{2592}-\frac{23}{100}\frac{1709}{1296}
       +10\left(\frac{36}{81\cdot64}+\frac{49}{81\cdot128}
                      +\frac{83}{256\cdot128}\right)
   <\frac{13}{24}.
 \end{aligned}
~~~

Here $\sum_{i\ge8}i^2/2^i=83/128$ and $\lceil\log_2(i+1)\rceil\ge4$ in that tail. The decimal comparison of $\delta_{55}$ follows from $\tau>1176/1000$ and $(1176/1000)^{100}>2^{23}$. Thus an explicit infinite-degree moment is below the target $2/3$ on this class. Controlling the unrestricted moment still requires an estimate for the larger stable degrees.

## Which improvements could make the limit vanish

Write $\eta_j=c_j/2^{j+1}$ and $m=2^j$. If the gap fails, then

~~~math
          \limsup_{j\to\infty}
           \frac{j^4\eta_j}{(\log j)^3}\ge\frac{27}{4(\log2)^4}.         \tag{5}
~~~

Indeed $D_{2^j}/2^j\to1$ in that case. The asymptotic height bound with constant $9/4$ gives $\liminf j^3 f_j/(\log j)^3\ge9/(4(\log2)^4)$ by the same substitution as in (3). Also $f_j=\sum_{k\ge j}\eta_k$ and $\sum_{k\ge j}(\log k)^3/k^4\sim(\log j)^3/(3j^3)$ by integral comparison. These two inequalities give (5). [Louboutin's asymptotic estimate as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

There is a finite arithmetic restriction on each positive increase. Let $P$ attain $D_{2m}$ and write $H=\log M(P)$. Every nontorsion unit of degree $e$ satisfies

~~~math
             \log M(\alpha)-H>(\log2)(\eta_j-e/m).
~~~

In fact the multiple-degree construction gives $D_m/m\ge 1-\log_2 M(\alpha)-e/m$ whenever $M(\alpha)<2$; the same inequality is automatic for $M(\alpha)\ge2$. The strict shell condition for $P$ gives $D_{2m}/(2m)<1-H/\log2$. Subtracting proves the assertion. In particular the new measure improves on **every** degree through $\lfloor m\eta_j/2\rfloor$ by more than $(\log2)\eta_j/2$ in logarithmic measure. A unit with measure equal to that of $P$ must have degree greater than $m\eta_j$. Thus the increases required by (5) cannot all come from rounding multiples of degrees in a fixed finite catalogue.
