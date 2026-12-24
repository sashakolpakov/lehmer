# The number of binary checksums with a large fiber

## A lower bound using three integer counts

Take an $n$-bit prime $p$, $x$ of order at least $n$ modulo $p$, $L=\lfloor n/2\rfloor$ and $M=2^L-1$. For $0\le A\le M$ write $`A_x`$ for its $L$ binary digits read at $x$ modulo $p$, with the units bit at $x^0$. Put

~~~math
 \begin{aligned}
 T&=\max_y\#\{A:A_x=y\},
 \\ N_s&=\max_y\#\{(A,B): A+B\equiv s\bmod M,\quad A_x+x^L B_x=y\},
 \\ V_r&=\#\{0\le s\lt M:2^L N_s^r\ge T^{r+1}\}.
 \end{aligned}
~~~

Both integers in a pair range from zero to $M$ inclusive. The maximizing residue $y$ can vary with $s$. Equivalently, sort the $2L$-bit words into bins by their ordinary value modulo $M$. Count repetitions of the most frequent $x$-reading in each bin. At zero the complementary pairs $A=M-B$ give $`T\le N_0\le T+2`$ since $1-x^L\ne0$.

Uniform growth means that the number of distinct sums of subsets of the first $n$ powers is at least $e^{cn}$ for some absolute $c>0$ and every such input at all sufficiently large $n$.

**Theorem.** Uniform growth is equivalent to the following lower bound. There is **one integer** $r\ge3$ such that for all sufficiently large $n$, at every such $p,x$,

~~~math
                     \boxed{V_r^r\ge 4^L.}                       \tag{1}
~~~

It suffices to prove this only for orders in $(\sqrt p,(p-1)/2]$, on a proportion tending to one of the primes along arbitrarily large bit lengths. One may replace $4$ by any fixed real number greater than $2$, allowing $r$ to depend on the choice. The bound (1) remains open.

The distinction between $2$ and $4$ comes from the following limit. Under failure of uniform growth there is a **single sequence** of inputs in this smaller order range on which, for every fixed real $`0<t<1`$,

~~~math
 \boxed{\displaystyle
 \frac1L\log_2\#\left\{s:
       \frac{N_s}{2^L}\ge\left(\frac{T}{2^L}\right)^{1+t}\right\}
                  \longrightarrow t.}                            \tag{2}
~~~

In particular $`V_r=2^{L/r+o(L)}`$ for each fixed $r\ge3$. The [earlier two-reading bound](a-second-binary-reading-at-the-full-prime-width.md#two-counts-of-ordinary-pairs) counts pairs over all checksums together. Here we control the peak separately in every bin, including the exponentially rare bins responsible for (2).

## A finite lower bound at every input

Write $`a=\log_2(2^L/T)`$. For $0\le m\le L-1$,

~~~math
    m\le a/r\qquad\Longrightarrow\qquad
                V_r\ge\sum_{j=0}^m\binom Lj .                    \tag{3}
~~~

Indeed take any $s$ with $j\le m$ ones. In a largest fiber for $`B_x`$, freeze the digits on those $j$ sites to their most frequent joint pattern, keeping at least $T/2^j$ choices. Change those digits of $B$ to ones. The new $`B_x`$ is constant on this family and all the new words are distinct. Put $A=M-B+s$. The addition sets just those $j$ zero digits of $M-B$ to ones. Thus $`A_x`$ is also constant and $`N_s\ge T/2^j`$, as required.

For fixed $r\ge3$ this already gives, uniformly at **every** eligible prime and multiplier,

~~~math
      \ln V_r\ge
         \left(\frac{27}{4r\ln2}-o(1)\right)
                 L\frac{(\ln\ln L)^4}{(\ln L)^3}.
~~~

Indeed the [finite bound on the largest binary atom](the-degree-correction-in-the-finite-prime-bound.md#a-lower-bound-at-every-multiplier) applied at length $L$ gives $a\ge(9/(4\ln2)-o(1))L(\ln\ln L/\ln L)^3$. Take $m$ equal to the floor of this lower bound divided by $r$ in (3) and use $\ln\binom Lm\ge m\ln(L/m)$ with $\ln(L/m)\sim3\ln\ln L$. The exponent per site still tends to zero.

For completeness uniform exponential growth forces $a\ge cL$ for some $c>0$. The support $Y$ of $`A_x`$ must grow exponentially, since the full support at $n$ has size at most $`2|Y|^2`$. For any positive integer $h$,

~~~math
                |Y|T^h\le(2^h+1)^L .
~~~

Take one binary representative for each element of $Y$ and add to it $h$ independently chosen words from a largest fiber with weights $2^0,2^1,\ldots,2^{h-1}$ in the integer coordinate space. Reading at $x$ determines the representative by subtracting the known contribution. Subtraction of that representative then recovers all $h$ words by binary expansion. This proves the inequality. Consequently $`\log_2 |Y|\le ha+L\log_2(1+2^{-h})`$, so a sufficiently large fixed $h$ works.

Now take $`0<c\le1`$, $m=\lfloor cL/r\rfloor$. Since $\binom Lm\ge (L/m)^m$, the lower limit of $`r\log_2 V_r/L`$ is at least $`c\log_2(r/c)`$. This tends to infinity with $r$, proving the forward direction of (1).

## A Fourier estimate in one bin

Write $`s_i`$ for the bits of the representative $`0\le s<M`$, starting at zero. For $`1\le b<L-1`$, among $b\le i\le L-2$ form the two sets

* $I$ consists of sites where some one of the preceding $b$ bits equals $`s_i`$.
* $J$ consists of sites where the preceding $b$ bits contain both digits.

We have $J\subseteq I$. Each omitted site in this range follows a run of at least $b$ equal bits, ending just before the site. Those runs are disjoint, so $`|I|\ge L-b-1-L/b`$.

For a uniform frequency $y$ modulo $p$ put $`D_y(z)=1-\cos(2\pi yz/p)`$ and define

~~~math
       u_i=(1-x^L)x^i,\qquad v_i=(1+x^L-x)x^i,\qquad
       c_b=\frac{2^{-b-4}}{b+2}.
~~~

Then

~~~math
   \frac{N_s}{2^L}\le 2^{-L}+
       2\mathbb E_y\exp\left(-c_b\left[
           \sum_{i\in I}D_y(u_i)+\sum_{i\in J}D_y(v_i)\right]\right).
                                                                    \tag{4}
~~~

To prove this, use binary addition with incoming and outgoing carries satisfying

~~~math
      A_i+B_i+c_i=s_i+2c_{i+1},\qquad c_L=c_0.
~~~

The initial carry is $(A+B-s)/M$. The value $2$ accounts for the extra pair $A=B=M$ at $s=0$. Otherwise the whole path uses carries $0,1$. Conversely these equations count each remaining pair exactly once.

Use a two-by-two matrix at each site with incoming carry indexing the row. Each allowed bit pair contributes

~~~math
     \tfrac12 \exp\big(2\pi {\rm i}y(A_i x^i+B_i x^{L+i})/p\big)
~~~

in the outgoing column. Each incoming carry has exactly two choices. The matrix norm given by the largest absolute row sum is at most one. The trace of the product is the Fourier sum over the remaining pairs divided by $2^L$. Its modulus is bounded by twice the product of the norms of any consecutive blocks.

At a digit with $`c_i\ne s_i`$ the two choices are $01,10$ and preserve the carry. At a digit with $`c_i=s_i`$ the two choices are $00,11$ and allow either outgoing carry. Thus the carry may always stay fixed. A preceding occurrence of $`s_i`$ allows us to arrange $`c_i=1-s_i`$ from either incoming state at $i-b$. A preceding occurrence of $`1-s_i`$ likewise allows $`c_i=s_i`$.

Use the window $[i-b,i+1]$. For each incoming state, a site of $I$ allows two paths with the same final carry differing by the swap at $i$ and identical elsewhere. The change of reading is $`u_i`$ up to sign. A site of $J$ also allows a pair with the same final carry obtained by changing $00$ to $11$ at $i$ and lowering $`A_{i+1}`$ by one. Indeed at $i+1$ choose $`A_{i+1}=1, B_{i+1}=1-s_{i+1}`$ before lowering, so the extra carry compensates exactly. This change is $`v_i`$.

For two unit phases at difference $2\pi yz/p$ the loss in the triangle inequality is

~~~math
          2-2|\cos(\pi yz/p)|\ge D_y(z)/2 .
~~~

Each path has weight $2^{-b-2}$. Using the larger of the available losses, the norm of the window is at most

~~~math
 \exp\left(-2^{-b-4}
    \big(\mathbf 1_I(i)D_y(u_i)+\mathbf 1_J(i)D_y(v_i)\big)\right).
~~~

For each residue of $i$ modulo $b+2$ the windows are disjoint. Take the geometric mean of the resulting bounds for the whole product. Fourier inversion and the one extra pair give (4).

## Separating the two lists of powers

Suppose $\alpha$ is a nontorsion algebraic unit reducing to $x$, with degree $d$ and log Mahler measure $H$. Work along any sequence with

~~~math
             H\to0,\qquad d\ln(6n)=o(LH).                          \tag{5}
~~~

Choose $b\to\infty$ slowly enough that $`H\le c_b`$ and $b=o(L)$, for example $`b=\lfloor\frac12\log_2(1/H)\rfloor`$ eventually. We claim uniformly over all bins that

~~~math
       \boxed{\displaystyle
       \ln(2^L/N_s)\ge (L+|J|)H-o(LH).}                            \tag{6}
~~~

Take $g=\lceil 3d\ln(6n)/H\rceil+2=o(L)$, and truncate $I,J$ to indices below $L-g$, obtaining $I',J'$. We lose only $o(L)$ terms. A signed return on the two lists has the form

~~~math
 (1-x^L)F(x)+(1+x^L-x)G(x)=0\bmod p,
~~~

where $F,G$ have coefficients in $`\{0,1,-1\}`$ on $I',J'$ respectively, zero elsewhere. This is equivalent to the two separate returns $F(\alpha)=G(\alpha)=0$.

Indeed the polynomial on the left has degree less than $2L$ and coefficient one-norm at most $5L$. If its value at $\alpha$ is nonzero, the absolute norm is at most $`(5L)^d e^{2LH}<p`$ by (5), contradicting divisibility by $p$. Now the exact equality is

~~~math
         F(\alpha)+(1-\alpha)G(\alpha)
                    =\alpha^L(F(\alpha)-G(\alpha)).
~~~

At every embedding with $`|z|=|\sigma\alpha|>1`$, the left side has modulus at most $`3L|z|^{L-g}`$, so $`|F(z)-G(z)|\le 3L|z|^{-g}`$. At the other embeddings the difference is at most $2L$. The absolute norm of $F(\alpha)-G(\alpha)$ is therefore at most $`(3L)^d e^{-gH}<1`$. This forces equality of the two values, and $(2-\alpha)G(\alpha)=0$ gives their vanishing since $2$ is not a unit. The converse is immediate by reduction.

For Haar characters $\chi$ of the additive group $\mathbb Z[\alpha]$, put

~~~math
       P_\alpha(H)=\sup_{m\ge1}\frac1m\ln\mathbb E_\chi
                  \exp\left(H\sum_{i\lt m}\Re\chi(\alpha^i)\right).
~~~

The supremum equals the limit by superadditivity. The [limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $`P_\alpha(H)=o(H)`$.

In (4) discard the trimmed sites and replace $`c_b`$ by $H$. Factor out $`\exp(-H(|I'|+|J'|))`$. In the remaining integral replace each $e^{H\cos\theta}$ by $1+H\cos\theta$ at total multiplicative cost $\exp(O(LH^2))$. The integral of this product counts signed returns with weight $H/2$ per nonzero coefficient. By separation it factors as the product of the two signed return sums at $\alpha$ on $I',J'$. Each is at most its full length-$`L`$ counterpart by positivity of the counts. Each full sum is bounded by $`\exp(LP_\alpha(H))`$ by $1+H\cos\theta\le e^{H\cos\theta}$. Thus

~~~math
 \frac{N_s}{2^L}\le 2^{-L}
       +2\exp\big(-H(|I'|+|J'|)+2LP_\alpha(H)+O(LH^2)\big).
~~~

This proves (6) since $`|I'|=L-o(L)`$, $`|J'|=|J|-o(L)`$ and $LH\to\infty$.

## Counting the large bins

An interval of $m$ bits has at most $e^{mH}(1+2m)^d$ distinct readings at $x$. Indeed, before reduction the absolute values at the embeddings are bounded by $`m\max(1,|\sigma\alpha|)^m`$ after removing the common shift. Two different values are at least one apart at some embedding by the norm. Packing balls of radius $1/2$ in the maximum embedding norm proves the estimate, counting each complex pair in two real dimensions. Taking $s=0$ in (6) and using $`T\le N_0`$ now gives

~~~math
                  \ln(2^L/T)=LH+o(LH).                              \tag{7}
~~~

For the upper bound in (2), (6) and (7) require $`|J|\le(t+o(1))L`$. Aside from $b+1$ boundary sites, all the other indices follow $b$ equal digits. Thus the union of maximal constant runs of length at least $b$ occupies at least $(1-t-o(1))L$ digits. Indeed a run of length $h$ accounts for at most $h$ such indices. There are at most $L/b$ long runs. Recording their endpoints in order costs $o(L)$ bits, by the binomial bound for choosing at most $2L/b$ endpoints among $L+1$ positions, allowing coincident endpoints at adjacent runs by recording starts and ends separately. Their constant values cost at most $L/b$ bits. Filling in the rest gives at most $2^{(t+o(1))L}$ choices.

For the reverse bound fix $`0<\epsilon<t`$ and put $m=\lfloor(t-\epsilon)L\rfloor$. For every $`0\le s<2^{m-1}`$ choose pairs with **complementary** high $L-m$ digits and low parts adding as ordinary integers to $2^m-1+s$. Their sum is $M+s$, and there are $2^{L-m}(2^m-s)\ge2^{L-1}$ such pairs. The high parts contribute a constant plus one scaled reading of length $L-m$, the low parts two readings of length $m$. The packing estimate gives

~~~math
        N_s\ge 2^{L-1}\exp\big(-(L+m)H-3d\ln(1+2L)\big).
~~~

Using (5) and (7), these bins all qualify in (2) for sufficiently large $L$. Let $\epsilon$ decrease to zero. This proves (2) along every sequence satisfying (5).

## Prime quantifiers

If uniform growth fails, the [common lift at a small binary rate](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) gives nontorsion units of arbitrarily small positive $H$. For each fixed such unit of sufficiently small $H$, the [prime ideal count](one-short-nonzero-sum-of-forward-and-reverse-powers.md#keeping-the-prescribed-orders-in-every-bit-interval) gives a positive proportion of the primes of every sufficiently large bit length with a square reduction of order above $\sqrt p$. The proportion may depend on the unit. Choosing successively smaller $H$ and sufficiently large bit lengths gives (5), hence (2).

Even if (1) is assumed only on the restricted sets of primes stated above, choose each bit length from the asserted sequence, large enough both to meet the positive proportion for the current unit and to make $d\ln(6n)/(LH)$ arbitrarily small. Then (1) contradicts (2) at $t=1/r$. This finishes the equivalence.
