# Every real geometric set of exponents is dissociated at a reciprocal unit with at most two expanding conjugates

Let $\alpha$ be an algebraic unit of infinite multiplicative order whose minimal polynomial is reciprocal and which has at most two distinct conjugates outside the unit circle. Let $I$ be any finite set of integers contained in an affine image of a real geometric progression. Explicitly its members have the form $u+v r^j$, with fixed real $u,v$, real $r>0$ different from one, and distinct integer indices $j$. Then **all binary subset sums of the powers $\alpha^i$ for $i\in I$ are distinct**. The gaps in the indices $j$, the ratio $r$, and the size of $I$ are unrestricted. The result includes every Salem number and its negative. For example every finite subset of the powers at positions $1,2,4,8,16,32,64,\ldots$ is decoded uniquely at all these marks.

At an original prime put $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and require $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$. If the signed relations on its prefix lift to such a mark, this gives exactly $2^{|I|}$ sums for every such $I\subset[0,a)$. For a positive Salem mark $b$, if **one** signed relation on the prefix has all but one of its positions in such a progression, at least every 347th original position has distinct sums, and every 241st passes the weighted cap. The same percentages hold when all the progression sites in that relation move by at most one quarter of the terminal gap of an actual integer reference progression as specified below, in addition to the arbitrary extra position. These conclusions concern the whole prefix. A uniform fraction for arbitrary original inputs remains open. [Signed transfer on the original width](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [Positive-real weighted bound](full-weighted-subset-bounds-below-the-golden-ratio.md)

## Four integer sites force a rational power of the ratio

For four or more occupied sites take $v\ne0$, pass to $r^{-1}$ if necessary to obtain $r>1$, and subtract the minimum exponent index from all the indices. Divide these new indices by their gcd and raise $r$ to that gcd. We show this normalized ratio is rational. Fix the least positive occupied index $k$. For every occupied $j$, the quotient $(r^j-1)/(r^k-1)$ is rational because the affine images are integers. An occupied $j>k$ therefore gives a nonzero polynomial equation over $\mathbb Q$ for $r$.

For any conjugate $z$ of $r$, write $c=(z^k-1)/(r^k-1)$. This is nonzero because $z^k=1$ would imply $r^k=1$. Rationality of all the quotients gives $z^j=1+c(r^j-1)$ at each occupied index. Taking squared absolute values gives the following equality at the four or more distinct positive arguments $X=r^j$, with $\tau=2\ln|z|/\ln r$.

~~~math
       X^\tau=|c|^2 X^2+2\mathop{\mathrm{Re}}(c\overline{1-c})X+|1-c|^2 .
~~~

A nonzero linear combination of $m$ distinct real powers of $X$ has at most $m-1$ distinct positive zeros. Divide by the lowest power and apply Rolle's theorem inductively to the derivative. After combining any equal powers, the displayed difference has at most four terms, so it must vanish identically. The nonzero quadratic leading term forces $\tau=2$ as $X\to\infty$. The constant coefficient then forces $c=1$. Hence $(z/r)^j=1$ for each occupied $j$. Their gcd is one, so $z=r$. Separability gives $r\in\mathbb Q$.

This also gives three as an upper bound for the intersection of a real geometric progression and an arithmetic progression if no positive power of the ratio is rational. Dubickas and Jankauskas had obtained three outside a cubic exception, and six in that exception. The four-point argument above applies in the cubic case as well. [Dubickas and Jankauskas, *On the intersection of infinite geometric and arithmetic progressions*](https://doi.org/10.1007/s00574-010-0025-9)

## A large terminal gap in a primitive integer realization

Suppose some nonempty signed word on such a set vanishes. Remove unused sites. Taking $r^{-1}$, reversing all integer positions and translating if necessary, we can order the occupied exponents by increasing $r^j$ with $r>1$. Reversal preserves vanishing at a reciprocal mark. Shift the least index $j$ to zero and divide all indices by their gcd, raising $r$ to that gcd. Write the resulting rational as $s/t$ in lowest terms with $s>t\ge1$, and the greatest index as $J$. Before translation and scaling the integer positions are represented by $s^j t^{J-j}$ for the occupied indices $j$, including zero and $J$.

The gcd of their differences from $t^J$ is $s-t$. It is coprime to $st$ because it divides $s^J-t^J$. Modulo this gcd both $s,t$ are invertible, and $(s/t)^j=1$ at all occupied indices. Their gcd is one, so $s/t=1$ in these residues. Conversely every difference is divisible by $s-t$. Thus the primitive positions are
```math
            w_j=\frac{s^j t^{J-j}-t^J}{s-t}.
```
Every integral realization, after translation and reflection, is a positive integer multiple of these positions by Bézout's identity. If $l$ is the second largest occupied index, then its primitive terminal gap and span satisfy
```math
        G'=\frac{s^l(s^{J-l}-t^{J-l})}{s-t}\ge s^{J-1},
        \qquad N'=\frac{s^J-t^J}{s-t}\le J s^{J-1}.
```
In particular on any such integer realization with terminal gap $G$ and span $N$ one has $N\le G(1+\log_2 G)$. This includes ratios arbitrarily close to one.

In proving dissociation we can absorb the positive integer dilation into the mark by taking the corresponding power of $\alpha$. Every conjugate of the power is the image of a conjugate of $\alpha$, so the new mark is still a nontorsion reciprocal unit with at most two expanding conjugates.

## Bounds for the exhaustive check

At a putative mark write $R$ for its house, the greatest of its conjugates' moduli, $h=\ln R$ and $d$ for its degree. Kronecker's theorem gives $R>1$. Leading-term comparison gives $R<2$. At a terminal gap $G$ in a word of $m$ terms, the triangle inequality at a conjugate of modulus $R$ gives

~~~math
      e^{hG}\le\min\{m-1,(1-e^{-h})^{-1}\},\qquad
      G\le U(h)=h^{-1}\ln(1+1/h).
~~~

The second inequality uses $e^h\ge1+h$. A nontorsion reciprocal irreducible has even degree, since an odd-degree reciprocal polynomial vanishes at $-1$. In degree two it is $X^2-tX+1$ with integer $|t|\ge3$, giving house at least $(3+\sqrt5)/2>2$. Thus $d\ge4$. Since $d\le N$, the geometric-support bound gives $d\le U(h)(1+\log_2 U(h))$ on a geometric support with at least four sites. Voutier gives $\ln M>V_d=\tfrac14(\ln\ln d/\ln d)^3$ for its Mahler measure $M$. There are at most two expanding conjugates, so $h\ge(\ln M)/2>V_d/2$. At a positive Salem mark $b$, one has $h=\ln b=\ln M>V_d$. [Voutier's explicit height bound](https://arxiv.org/abs/1211.3110)

The inequalities force $d<100000$ and $h>1/850$. Indeed $V_{100000}/2>1/850$, since $\ln100000<11.52$, $\ln11.52>2.44$ and $\ln z/z$ decreases above $e$. Hence $U(V_{100000}/2)<850\ln851<5800$ and $5800(1+\log_2 5800)<100000$. For larger $d$ put $z=\ln d$. The logarithmic derivative of $2/V_d$ with respect to $z$ is at most $3/z$. The logarithmic derivative of $U(V_d/2)$ is at most $6/z$ since $\ln(1+2/V_d)>1$. Writing $U=U(V_d/2)$, the logarithmic derivative of $U(1+\log_2 U)$ is at most $(6/z)(1+1/\ln(2U))\le9/z<1$. Thus the ratio of this upper bound to $d$ is decreasing. For $16\le d<100000$ the decrease of $V_d$ yields $h>1/850$. Below 16 Dimitrov's house bound gives $h\ge\ln2/(4d)$. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

One or two nonzero terms cannot return at a nontorsion mark. For a three-term signing $F=X^n+aX^u+b$ with $`a,b\in\{-1,1\}`$, the difference of $F$ and $`bF^*`$ is $a(X^u-b X^{n-u})$, where $`F^*`$ is its reversal. A common nonzero root is torsion unless this difference vanishes identically. That requires $n=2u,b=1$, when $X^{2u}\pm X^u+1$ also has only torsion roots.

For four or more terms use the primitive realization. It has $s^{J-1}\le G<5800$, whence $J\le13$ and $m\le14$. Since $J\ge3$, $s^2\le G<850\ln13<2209$, yielding $s\le46$. The exact integer cutoff $20^G<(m-1)^{2550}$ follows from $e^3>20$ and $h>1/850$.

The verifier enumerates each coprime ratio and occupied index subset within these bounds and accounts for every signing with highest coefficient one. A reciprocal minimal polynomial divides the signing and its reversal over the integers, and its reduction stays monic of the same degree at every prime. Writing $D$ for the common gcd degree modulo two, it is therefore enough to consider $4\le d\le D$. For $D\le128,512,2048,8192,32768$, respectively, the corresponding lower bounds are $h>1/L$ with $L=250,340,450,575,725$. Indeed $V_D/2>1/L$ at each listed endpoint, and the house bound handles $d<16$. This discards a support when $20^G\ge(m-1)^{3L}$. For every remaining signing, a gcd degree below four modulo 65537 also suffices to exclude it. Finally the verifier computes the integral gcd for every survivor. Every such gcd of degree at least four factors entirely into cyclotomic polynomials. The check covers 2,154 supports, 169,736 signings and 2,152 integer gcd calculations. [Exact verifier using python-flint](verify_salem_geometric_exponents.py)

The verifier also has a separate `--salem` mode. For one expanding conjugate, $V_{40000}>1/400$, $U(V_{40000})<400\ln401<2400$, and $2400(1+\log_2 2400)<40000$. The derivative argument yields $d<40000$, $h>1/400$, $J\le12$, $s^2\le G<400\ln12<1000$, and $20^G<(m-1)^{1200}$. Without the degree-dependent binary height filter this gives 1,005 supports, 54,016 signings and 3,204 integer gcd calculations. The verifier checks the Voutier constants with interval arithmetic.

## One arbitrary extra position

Now fix a positive Salem mark $b$. Suppose all but one site of a signed relation form a geometric core as above. The trinomial argument gives at least three sites in the core. At four or more core sites use the normalized rational ratio and orient as above. At three, orient with the larger adjacent gap at the top. Let $A$ be the resulting terminal gap, and put $U=U(h)$. The reference span is at most $A(1+\log_2 A)$ for a rational normalized core, and at most $2A$ for a three-site core. In the latter case we can use $2A$ below, since all bounds substituting $3U$ or $6U$ for $A$ exceed two in their logarithmic factors. If the extra position is below the core minimum or above its maximum, the protruding distance is at most $U$ by applying the terminal-gap estimate to the word or to its reversal. If it lies below the next-to-largest core site, the core's terminal gap remains a terminal gap of the full word.

If the extra position lies in the terminal gap, the upper part of that gap is at most $U$. The remaining part lies immediately below two occupied sites. When the extra position lies above the core maximum, the full core gap likewise lies below the top two. In either case the gap $B$ below the top two satisfies
```math
        (b-1)e^{h B}\le(1-e^{-h})^{-1}.
```
Indeed a normalized binomial end has magnitude at least $b-1$. Thus $B\le h^{-1}\ln((1+1/h)/h)\le2U$. We obtain $A\le3U$ in all cases and full span at most $3U(1+\log_2(3U))+U$.

Consequently $d\le4U(1+\log_2(3U))$, which forces $d<250000$ and $h>1/500$. At $250000$ one has $\ln d<12.5$, $\ln12.5>2.52$, $V_d>1/500$, and $U(V_d)<500\ln501<3150$. The last upper bound on $d$ at $U=3150$ is less than 250000. The same logarithmic derivative comparison works beyond that degree. Monotonicity down to degree 16 and the house bound below 16 then give the stated lower bound on $h$. Since $347/500>\ln2$ and $241/500>\ln((1+\sqrt5)/2)$, periodic selection gives the two fractions.

## Moving all the core sites and one arbitrary site

Take any core of distinct integer positions in an affine real geometric progression, oriented as above, with reference terminal gap $A$ and reference span $N_0$. The reference positions themselves must be integers. Move each position by at most $A/4$, requiring distinct final positions. Allow one further arbitrary position. If a signed relation on a positive Salem mark uses these sites, then $d<320000$, $h>1/500$ and the same two positive fractions hold at every original width.

Indeed the largest core position remains the largest after the perturbations. Its new terminal gap is at least $A/2$, and the new core span is at most $N_0+A/2$. Inserting a single outlier, the monomial and binomial bounds from the preceding section force that new core gap to be at most $3U$, and a protrusion to contribute at most $U$. Hence $A\le6U$ and
```math
   d\le N_0+A/2+U\le6U(3/2+\log_2(6U))+U .
```
At $d_0=320000$, $\ln d_0<12.68$, $\ln12.68>2.538$ and $V_{d_0}>1/500$. Hence $U(V_{d_0})<3150$, $6U<18900<2^{15}$, and the right-hand side is below 320000. The ratio of that right-hand side to $d$ decreases for $d\ge d_0$ by the same derivative estimate used above, applied to each summand separately. This gives the claimed bounds.

For a seven-term instance let $S=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. Its exterior root is a positive Salem number. At that root there is a signed zero word
```math
          1-X^2-X^3+X^9+X^{14}+X^{26}-X^{27}.
```
Remove position 26. The positions $0,2,3,9,14,27$ differ by at most three from $-1,0,2,6,14,30$, which are $2^j-2$ for $0\le j\le5$. The reference terminal gap is 16. The entire word occurs on the native list and at unbounded eligible primes through signed transfer. [Degree-ten signature and original-prime realization](two-strides-of-an-isolated-end-pattern-force-a-positive-subset-fraction.md#an-explicit-finite-bound-for-a-positive-salem-root)

## A selection valid at every positive real radix

For an arbitrary $b>1$ and fixed indices $0\le j_1<\dots<j_m$, there are at most $m-1$ real numbers $r>1$ solving
```math
                         \sum_{i=1}^m\epsilon_i b^{r^{j_i}}=0
```
for any prescribed signs. To prove this let $L=\ln b>0$. The Taylor coefficients $a_k$ in $e^{Le^v}=\sum_{k\ge0}a_k v^k$ are all positive by expansion first in $Le^v$ and then in $v$. At $m$ increasing putative solutions $r_l$ the matrix has entries $\sum_{k\ge0}a_k(j_i\ln r_l)^k$. In the Cauchy–Binet expansion for every finite truncation, each minor is the product of generalized Vandermonde determinants at the increasing $j_i$ and increasing $\ln r_l$, multiplied by positive coefficients. These alternants are nonnegative. For positive nodes their determinants are nonzero by Descartes' rule of signs and have positive sign by taking successively widely separated nodes. A zero node follows by continuity. The summand for $k=0,1,\ldots,m-1$ is strictly positive even when $j_1=0$. Taking the limit gives a strictly positive determinant, contradicting the prescribed signed dependence.

For fixed $C>0$, this allows retaining a fixed positive fraction of any finite weighted set of positions while avoiding every signed return with support of the form $`u+\{r^j:j\in J\}`$, where $r>1$, $|J|=m$ and $J\subset[0,Cm]\cap\mathbb Z$. The base is allowed to depend on the support. Indeed the number of such supports up to translation is bounded by
```math
             N_m=(m-1)2^{m-1}\binom{\lfloor Cm\rfloor+1}{m}.
```
Normalize the global sign and count the possible bases by the determinant. Keep sites independently with probability $q$, then delete the lowest site of every fully selected forbidden support. The expected retained weight fraction is at least $q-\sum_{m\ge3}N_m q^m$. At most one occurrence of each shape starts at a given site, and the sum starts at three since distinct positive powers cannot be equal. The bound is positive for sufficiently small fixed $q$. For example at $C=2$ one may retain more than $1/200$, using $q=1/64$, $N_m\le(m-1)8^m$, and the differentiated geometric series. If every primitive signed zero word has an allowed shape, the retained positions have distinct sums.

The real-radix assertion includes genuine seven-site collisions. The polynomial $X^{63}-X^{31}-X^{15}-X^7-X^3-X-1$ is irreducible. Its unique positive root $b$ lies in $(1,2)$ by Descartes' rule and the endpoint signs. Its seven occupied positions are the translate by minus one of $1,2,4,8,16,32,64$. At this root it is a minimal signed word by degree and irreducibility. Its positive root is nonreciprocal. At unbounded eligible primes its finite signed relations agree with the native ones by the splitting-prime and norm estimates. [High-order splitting-prime realization](../2026-12-13/the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality)

~~~gp
F=x^63-x^31-x^15-x^7-x^3-x-1;
if(!polisirreducible(F)||polsturm(F,[0,+oo])!=1||polsturm(F,[1,2])!=1||F==Polrev(Vec(F)),error("seven-site mark"));
S=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; T=1-x^2-x^3+x^9+x^14+x^26-x^27;
if(T%S||vecmax(abs([0,2,3,9,14,27]-vector(6,j,2^(j-1)-2)))!=3,error("seven-term Salem word"));
q=1/64; z=8*q;
if(q-z^3*(2-z)/(1-z)^2<=1/200,error("retained fraction"));
~~~
