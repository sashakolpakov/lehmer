# One random mask excluding low rank arrays at almost every stride

## A simultaneous statement

Use the [minimizing pairs and retained strides (4)–(8)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#a-common-sample-size-for-almost-every-stride). Assume uniform growth fails. Throughout the retained bands take any minimizing pair and put

~~~math
 s=S_n(x)/n,\quad W=\tfrac12\ln(1/s),\quad T=\sqrt W\ln W,\quad
 X=e^W,\quad b=\lfloor n\sqrt s\,e^{-T}\rfloor .
~~~

We sample a single uniform $b$-set $I$ of positions in $[0,n)$. Write

~~~math
    d=\lfloor e^{T/8}\rfloor,\qquad M=\lfloor e^{T/4}\rfloor,\qquad
    N=\lfloor X/10\rfloor .
~~~

For each retained stride $r\in\mathcal R$ we allow any $D\subseteq[0,N)$ of at most $d$ integers. For an integer array $C$ with rows in $[0,n)$ and columns in $D$ consider the single reading

~~~math
       B_{r,D}(C)=\sum_{i=0}^{n-1}\sum_{a\in D} C_{ia} x^{r(i+na)}
              \pmod p .
~~~

Call the array eligible if every entry has magnitude at most $M$ and its nonzero rows use at most $M$ different vectors up to overall sign. Let $L(I)$ be the minimum number of positions to delete from $I$ so that **simultaneously** for every retained stride and every allowed column set there is no nonzero eligible array of reading zero supported on the remaining rows. The column set and the row vectors can be chosen after seeing the retained positions.

**Theorem.** For an absolute $c>0$ and all sufficiently large inputs as above,

~~~math
        \boxed{\displaystyle
               \mathbb E L(I)\le b\exp(-c\,e^{T/2}).}                  \tag{1}
~~~

For example, after these common deletions every nonzero signed array of reading zero on the remaining positions, with entries $0,\pm1$ and at most $d$ columns, must have rational rank greater than $\ln M/\ln 3$. A rank $k$ row space has an injective projection to $k$ coordinates, hence contains at most $3^k$ signed vectors. In particular all binary sums on the full rectangle are distinct whenever $`|D|\le\ln M/\ln3`$. Even with one column the theorem gives injectivity for all digits $0,\ldots,M$.

For the lower bound needed in the [deletion test (9)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-remaining-inequality), this gives a weaker sufficient target. With the same quantifiers on dyadic widths and the same option of a rate bounded below, it suffices to force

~~~math
              \mathbb E L(I)\ge b\exp(-e^{T/3})                       \tag{2}
~~~

at some minimizing pair, for this single simultaneous deletion problem. Indeed (1) contradicts (2) on all sufficiently large retained indices in case of failure. Individual ordinary binary collisions are allowed witnesses, and so are all the arrays above. The lower bound (2) remains open.

## A return polynomial with many labels at each site

Let $\beta$ be a nontorsion algebraic unit of log measure $`0<H\le 1/10`$, $J$ a set of $n$ distinct integer exponents, and $F$ a set of $m\ge1$ nonzero elements of $\mathbb Z[\beta]$, distinct up to sign. At each site choose either zero or an element of $\pm F$. Put

~~~math
       Z(u)=\sum_{\substack{z\in(\{0\}\cup\pm F)^J
                              \\ \sum_i z_i\beta^i=0}}
                   u^{|\mathrm{supp}\,z|}.
~~~

Suppose no nonzero return uses fewer than $K\ge2$ sites. Then for absolute constants $`C,c_0>0`$,

~~~math
     \boxed{\displaystyle
          \ln Z(u)\le C n m u(C K m u/H)^{K-1},
                  \qquad 0\lt u\le c_0 H/(K m) .}                   \tag{3}
~~~

This uses the number of sites, even if a single label is an element of high degree or has large coefficients.

### Changes to the contour argument

We give the details of the modifications to the [merging proof](../2026-12-22/merging-several-neighbors-at-once-in-the-return-polynomial.md#shapes-with-a-recorded-history). All supports in that proof now refer to the sites in $J$. There are $m$ possible leaves of cost one and no other leaves. Signs are normalized by the label at the least site, using $F$ as the positive representatives. A placement multiplies the label by $\beta^i$ as before. Only generate histories supported inside some translate of $J$. Every such history with fewer than $K$ leaves has nonzero label by hypothesis, and the list of normalized histories is finite. In the [common scalar product construction](../2026-12-22/a-two-sided-contour-bound-for-integer-relations.md#a-common-scalar-product) every nonzero label is cyclic on the strictly contracting embeddings, so the weight and the two operator sums apply without change. In particular use the same history weights $`\theta_f`$, with total $`N_j`$ at cost $j$ and the same denominator $`j^2(1+N_j)`$.

The [ordered tree count](../2026-12-22/merging-several-neighbors-at-once-in-the-return-polynomial.md#counting-the-histories) gives

~~~math
                1+N_j\le 2m(C K m/H)^{j-1}\qquad(1\le j\lt K).
~~~

Indeed each tree of total cost $j$ now has at most $m^j$ times the former leaf factor, including the additive ones in the recurrence. The score bound for summing over relative placements and the factors on nonmaximal children are unchanged. Histories remain distinct even for equal algebraic values. Merging neighbors uses disjoint site sets, so the same weight threshold $4^{1-j}$ is closed under every permitted merge of total cost below $K$.

Put $`B=C_* K m/H`$ with $`C_*`$ sufficiently large. There are at most $n m B^{j-1}$ vertices of cost $j$, at most $Kj m B^{j-1}$ conflicting with any fixed vertex. The sum of squared scores against a fixed vertex over cost $j$ is at most $(C m/H) B^{j-1}$. These follow by the weight threshold and the two operator sums exactly as in the tree count. In particular the number of scores at least $`\eta_l=1/(100\sqrt{K l})`$ is at most $l B^j$.

In the [evolving polynomial](../2026-12-22/merging-several-neighbors-at-once-in-the-return-polynomial.md#the-evolving-polynomial) the initial leaves at one site conflict with each other. Thus its constant coefficient is precisely $Z(u)$. With $\rho=Bu$ the complex shift bound still applies since $Kj m B^{j-1}\le (2B)^j$. In the cumulative cost of large groups, the bound for the center gains the factor $m$ while the bound $lB^j$ for neighbors is unchanged. This gives $C n m u(C'\rho)^{K-1}$ in place of (6) there. In the [case with no group](../2026-12-22/merging-several-neighbors-at-once-in-the-return-polynomial.md#the-case-with-no-group), set $a=u/\sqrt{\rho}$ and use shift magnitude $t=4K\ln(1/\rho)$. The quadratic error is

~~~math
      O(t^2 a m/H)=O(K\sqrt{\rho}\ln^2(1/\rho))
~~~

by the new square sum. Thus the no-group charge is still at most $2u^j\rho^K$ per removed center of cost $j$. The total weight of centers is at most $n m u/(1-\rho)$. Multiplying the same step inequalities proves (3).

## Applying the estimate to the arrays

At our minimizing pair let $\alpha$ be the lift in [the stride proof](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted), of degree $f$ and log measure $`H_0\sim s`$. Fix $r\in\mathcal R$ and put $\beta=\alpha^r$. By (7)–(8) there,

~~~math
              c_1\sqrt s\, e^{-T/4}\le H=\ln M(\beta)\le 3\sqrt s .
~~~

All zero readings for the arrays lift to zero at $\beta$. Indeed a nonzero evaluation has log absolute norm in $\mathbb Q(\alpha)$ at most

~~~math
    n N r H_0+ f\ln(n d M)\le(1/5+o(1))n\lt\ln p ,
~~~

using $f\ln(4n)=o(ns)$ and $W=O(\ln n)$. On the algebraic side every nonzero polynomial in $\beta$ with integer coefficients of one-norm at most $\exp(3T/2)$ has nonzero value, with no restriction on degree. This is exactly the [single-digit theorem (1)](one-base-digit-common-to-all-short-relations.md#which-digit-must-change) applied at $\alpha$ to a minimal subsum with all exponents divisible by $P^+(r)\ge e^{6T}$. The exponent gcd of the minimal polynomial of $\alpha$ is one by the stride proof.

Fix $D$ and any list of $1\le m\le M$ nonzero row vectors $v$ on $D$, distinct up to sign with entries bounded in magnitude by $M$. Use as labels

~~~math
                    F=\left\{\sum_{a\in D}v_a\beta^{na}:v
                                   \text{ in the list}\right\}.
~~~

They are nonzero and distinct up to sign by the one-norm exclusion. Since all exponents $i+na$ are distinct for distinct pairs, no nonzero return on fewer than $`K=\lfloor c_2 e^{T/2}\rfloor`$ sites is possible. Its polynomial would have one-norm at most $`K d M<\exp(3T/2)`$. With $u=\mathrm e b/n$ we have

~~~math
                   K m u/H\ll c_2 .
~~~

Choose the absolute $`c_2>0`$ small enough for (3) and for its exponential base to be at most $1/2$.

Let $`L_0(I)`$ count the minimum deletions for this one list at the chosen stride. In $I$ pack a maximal family of nonempty returning words on disjoint sites. Their sum is a return whose support has at least $`L_0(I)`$ sites, since it meets every return in $I$. Include the zero word for the empty packing. A prescribed support of size $j$ is present with probability at most $(b/n)^j$. Thus

~~~math
         \mathbb E L_0(I)\le\ln\mathbb E e^{L_0(I)}
                        \le\ln Z(u)\ll b m 2^{-K}.
~~~

Finally there are at most $2X+1$ strides, at most $(N+1)^d$ column sets and at most $(2M+1)^{dM}$ lists per set, allowing zero padding. The log of their product is

~~~math
                O(W d+T d M)=o(K).
~~~

Taking the union of the deletions for every list and summing the expectations gives (1). This union is the reason the same remaining set works for every choice of the row vectors and their placements.
