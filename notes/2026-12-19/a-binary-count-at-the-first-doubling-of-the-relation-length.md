# A binary count at the first doubling of the relation length

We change the finite selection rule. A short signed relation has a precisely specified price. This gives a series with one term per doubling of the selected relation length, even when a length reappears arbitrarily often. Its convergence would prove uniform exponential growth. There is also an additive $o(1)$ comparison of two Abel sums, one for this selection rule and the other for the original ordinary minima.

## Finite test

Write $n_j=2^j$. For $n=n_j$ use all primes $2^{n^2-1}<p<2^{n^2}$ and all $x$ of multiplicative order at least $n^2$ modulo $p$. Let

~~~math
  Y_m(x)=\#\left\{\sum_{a=0}^{m-1}v_a x^a:v_a\in\{0,1\}\right\}.
~~~

Take $d(x)$ to be the least $1\le k<n$ for which

~~~math
  \sum_{a=0}^k b_a x^a=0\pmod p,\qquad
  b_a\in\mathbb Z,\qquad b_k\ne0,\qquad
  \sum_{a=0}^k |b_a|\le 2^{k+1}.
~~~

If the set is empty use $d(x)=n$. Choose any pair minimizing the integer

~~~math
                  Y_n(x)(2n)^{2d(x)}.
~~~

Put $d_j=d(x_j)$ at the chosen pair and set

~~~math
  t_j=2\ln(2n_j),\qquad
  F_j=\ln Y_{n_j}(x_j)+t_j d_j,\qquad
  f_j=F_j/n_j,\qquad u_j=t_jd_j/F_j.
~~~

Begin at any sufficiently large fixed index $j_0$. Keep $j_0$. After keeping $h$, keep the **first** $j>h$ with $d_j\ge2d_h$. Stop if there is none. Call the set of kept indices $K$.

**Theorem 1.** The following assertions are equivalent, for any choices at ties.

1. For some $c>0$, at every sufficiently large prime $p$, with $m=\lceil\log_2p\rceil$, every multiplier of order at least $m$ satisfies $Y_m(x)\ge e^{cm}$.
2. The Abel means $\sum_{h\in K}u_h z^h$ stay bounded as $z\uparrow1$.
3. $\sum_{h\in K}u_h<\infty$.

One may replace $u_h$ in the test by $h d_h/\ln Y_{n_h}(x_h)$, since convergence forces $u_h\to0$ on an infinite $K$ and $u_h/(1-u_h)=t_hd_h/\ln Y_{n_h}(x_h)$. The upper bound in assertion 2 remains open.

If assertion 1 fails, all sufficiently late selected multipliers have algebraic lifts at which **every** positive power preserves degree. On $K$ the degrees grow at least geometrically, so even allowing different exponents, two distinct sufficiently late kept lifts cannot have conjugate powers. See [the simultaneous counts](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md).

## Why the length in the test is exact

Write $L_m(\alpha)=\ln Y_m(\alpha)$ for a nontorsion algebraic unit, $d(\alpha)$ for its degree, and $H(\alpha)$ for the natural logarithm of its Mahler measure. For all sufficiently large $j$,

~~~math
        F_j=\min_\alpha\{ L_n(\alpha)+t_j d(\alpha)\}.                 \tag{1}
~~~

Every modular minimizer has a minimizing lift with $d(\alpha)=d_j$ and exactly the same binary partition in width $n$.

Here are the estimates used for the transfer. The [power basis volume bound](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis) gives

~~~math
             L_v(\alpha)\le v H(\alpha)+d(\alpha)\ln(2v)
                         \qquad(v\ge1).                               \tag{2}
~~~

Indeed for $v\ge d$ the volume gives $2^d\binom vd^{1/2} v^{d/2} e^{(v-1)H}$ as an upper bound for the number of readings, using the nonzero integral discriminant. For $v<d$ use $2^v$. The degree-ten trial with $H<0.163$ gives a native score below $0.17n$ eventually. A native minimum exists since the score is the logarithm of a positive integer. A native minimizer has $d<n$ and $H<0.4$ by the [collision estimate (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs). Indeed log support dominates negative log collision probability, which is at least $n I(H)$ by subadditivity of the negative log collision probability, with $I(0.4)>0.34$ and $I$ increasing.

The [same prime estimate as for ordinary minima](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives a reducing root in the specified interval with the required order, since $d\ln(n^2)=o(n^2)$ and $H<0.4$. Reduction cannot increase the count. The minimal polynomial has coefficient one-norm at most $2^d e^H<2^{d+1}$ by multiplying the root factors. Thus $d(x)\le d$ and the modular minimum is at most the native one.

Conversely every modular winner has a binary collision. Trim it and take a monic irreducible factor $P$ vanishing at $x$. Its constant coefficient is a unit. The [ordinary lift argument](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) excludes cyclotomic factors at this order and identifies the binary partition with that at a root $\alpha$ of $P$. In fact $M(P)\le\sqrt n$ from the collision, and any nonzero value of a difference at $\alpha$ has absolute norm at most $n^n(\sqrt n)^n<p$. Thus $H(\alpha)<0.4$ as above, and $d(x)\le d(\alpha)$.

For the reverse inequality take the relation in the definition of $d(x)$, writing its polynomial as $B$ and $k=d(x)$. We have $k\le0.17n/t_j$. If $B(\alpha)\ne0$, its absolute norm is a positive integer divisible by $p$, yet

~~~math
        |\mathop{\mathrm{Norm}} B(\alpha)|
           \le 2^{(k+1)d(\alpha)} e^{kH(\alpha)}
           =\exp(o(n^2))\lt p .
~~~

Thus $P\mid B$ and $k\ge d(\alpha)$. This proves (1) and the asserted transfer, even at ties.

## The Abel sums for the two selection rules

Let $s_j$ be the [unpenalized minimum](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) of $\ln Y_{n_j}(x)/n_j$ in the same experiment. Both $s_j,f_j$ are eventually nonincreasing by concatenation and (1). Set

~~~math
    \delta_j=\ln(s_{j-1}/s_j),\quad
    \Delta_j=\ln(f_{j-1}/f_j),\quad W_j=\ln(f_j/s_j)\ge0.
~~~

We have the unconditional tail comparison

~~~math
   \boxed{\displaystyle
     \sum_{j>J}(\Delta_j-\delta_j)z^{j-J}
                         =W_J+o(1)\qquad(z\uparrow1)}                 \tag{3}
~~~

for every sufficiently large fixed $J$. In particular the error in replacing the ordinary series by the new series after this initial correction tends to zero, even in a divergent case.

Indeed an ordinary minimizing lift in width $n_j$ has degree below $n_j$. Test it at the larger width $n_{j+l}$ by concatenation to obtain

~~~math
             s_{j+l}\le f_{j+l}\le s_j+2^{-l}t_{j+l}.
~~~

This also proves equality of the two limiting rates. Using $s_i\gg i^{-3}$ from the same ordinary estimate, at $l=\lceil6\log_2 i\rceil$ and $j=i-l$ this gives

~~~math
          0\le W_i\le\sum_{i-l\lt r\le i}\delta_r+O(i^{-2}).
~~~

As $\sum_{r\le N}\delta_r=O(\ln N)$ from a fixed starting index, we have $\sum_{i\le N}W_i=O((\ln N)^2)$. In particular $(1-z)\sum_{i>J}W_i z^{i-J}\to0$ by partial summation. Since $\Delta_j-\delta_j=W_{j-1}-W_j$, this proves (3).

## Charging all later visits to the first doubling

Concatenating the selected reading with itself gives

~~~math
  f_{j+1}\le f_j-\frac{(2t_j-t_{j+1})d_j}{2n_j}
              \le f_j(1-u_j/4).                                      \tag{4}
~~~

Consequently a positive limiting rate gives $\sum_j u_j<\infty$. By the [ordinary minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) this is the case under assertion 1.

Suppose instead that $s_j\to0$, so also $f_j\to0$. At every selected lift $\alpha_j$ the log measure $H_j$ tends to zero, since $I(H_j)\le f_j$ and $I$ is strictly positive away from zero. The [small-measure support theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and (2) give eventually

~~~math
     H_j+\frac{t_j d_j}{n_j}\le f_j
             \le H_j+\frac{3t_j d_j}{2n_j}.                            \tag{5}
~~~

The degrees tend to infinity by finiteness at bounded degree and measure. Thus $K$ is infinite. Testing the lift at the preceding index gives $\Delta_j\le 3u_j$ by (1), (2), (5) and $\ln(1+y)\le y$.

Let $h<h'$ be successive indices in $K$. For **every** $h\le j<h'$ test the later lift back at $h$. Equations (1) and (2) imply

~~~math
     f_h\le H_j+\frac{3 t_h d_j}{2n_h}
                \le f_j+3u_h f_h.                                    \tag{6}
~~~

This bounds the full decrease inside the interval in one step. In particular whenever $u_h\le1/6$,

~~~math
       \boxed{\displaystyle
        \sum_{h\le j\lt h'}\Delta_j
              \le 3u_h-\ln(1-3u_h)\le9u_h .}                          \tag{7}
~~~

There is no factor for the length of the interval. If $\sum_{h\in K}u_h$ converged, the hypothesis in (7) would hold eventually. Summation would give a positive limiting $f_j$, a contradiction. This proves the equivalence of 1 and 3. The equivalence of 2 and 3 is monotone convergence.

If $u_h\to0$ on the kept indices and $s_j\to0$, multiplication by $z^h$ in (7), followed by (3), gives

~~~math
    \sum_{h\in K} u_h z^h
        \ge \tfrac19 \sum_{j>j_0}\delta_j z^j-O(1)\qquad(z\uparrow1).
~~~

If $u_h$ fails to tend to zero, the kept series already diverges by its individual terms. The proof does not give the factor $1/9$ in that case.

## A shorter test on the sizes alone

The test may discard every kept index with

~~~math
                  d_h\le 2^h(\ln h)^3/h^{5+\epsilon}
~~~

for any fixed $\epsilon>0$. Indeed $f_h\ge s_h\gg(\ln h/h)^3$ by the ordinary degree bound, so the omitted $u_h$ have sum $O_\epsilon(1)$. More generally one may discard any family on which $\sum_h h^4 d_h/(2^h(\ln h)^3)<\infty$.

Thus the remaining estimates concern large, geometrically separated relation lengths. At every retained doubling past this cutoff, the number of binary sums, the short signed relation and the rule selecting the multiplier are all finite cyclic group data. The unrestricted convergence still needs a uniform estimate on these data.

## Locating the original ordinary decreases

There is a direct way to keep the full divergent mass, including arbitrarily large $u_h$. It works with the original ordinary decreases $\delta_j$. Use only doublings in

~~~math
      K_0=\{h\in K:d_h\ge 2^h/h^{15}\},\qquad
      \mathcal N=\bigcup_{h\in K_0}
           \{j:|j-h|\le10\log_2 h\}.
~~~

**Theorem 2.** If $s_j\to0$, then for all large $j$,

~~~math
       j\notin\mathcal N\quad\Longrightarrow\quad
                      \delta_j\le j^{-3}.                             \tag{8}
~~~

The same bound holds for the ordinary two-block loss $b_{j-1}$ at **every** ordinary minimizing choice. In particular the discarded tail of either sum from $J$ onwards is $O(J^{-2})$. Overlaps in $\mathcal N$ are counted once.

To see this set $l=j+\lceil7\log_2 j\rceil$. By concatenation of the ordinary winner, $f_l\le s_j+O(j^{-6})$. In the other direction test the selected lift at $l$ in the **ordinary** minimum at $j-1$. By (2) and (5),

~~~math
         s_{j-1}\le H_l+\frac{d_l\ln(2n_{j-1})}{n_{j-1}}
                    \le s_j+O(j^{-6})+O(j d_l/2^j).
~~~

If $\delta_j>j^{-3}$ then
$s_{j-1}-s_j\ge s_j\delta_j\gg j^{-6}(\ln j)^3$.
Hence $d_l\gg 2^j(\ln j)^3/j^7$. Take the last $h\in K$ with $h\le l$. We have $d_l<2d_h$ and $d_h\le2^h$. Consequently

~~~math
     j-7\log_2 j-O(1)\le h\le j+7\log_2 j+1,\qquad
     d_h\gg 2^h(\ln h)^3/h^{14}.
~~~

This implies the required membership. For the two-block loss use $b_{j-1}\le1-s_j/s_{j-1}\le\delta_j$ by concatenation and the lift of the ordinary winner.

One can put all the retained mass at the doubling indices themselves. Assign $j\in\mathcal N$ to the smallest $h$ in the union covering it and write $C_h$ for the sum of the $\delta_j$ assigned to $h$, starting at $j>j_0$. Then, unconditionally,

~~~math
 \boxed{\displaystyle
     \sum_{j>j_0}\delta_j z^j-\sum_{h\in K_0} C_h z^h
        \ \longrightarrow\ \sum_{\substack{j>j_0\\j\notin\mathcal N}}\delta_j
                              <\infty.}                                \tag{9}
~~~

In the positive-rate case all sums converge at one. Otherwise (8) treats the indices outside the union. Inside it, for all sufficiently large assigned $j$,

~~~math
       |z^j-z^h|\ll (1-z)(\ln j)z^{j/2}\qquad(0\lt z<1).
~~~

Since $\sum_{j_0<j\le N}\delta_j\ln j=O((\ln N)^2)$, partial summation makes the total error tend to zero. This proves (9). All terms in $C_h$ can be read with indices at most $h+\lceil10\log_2 h\rceil$. In particular $\sum_{h\in K_0} C_h<\infty$ is another equivalent test.

The same deletion estimate applies to any of the [ordinary record tests](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-combined-test-at-all-losses) by keeping $b_i$ only if $i+1\in\mathcal N$. It leaves their lower fractions of a divergent sum unchanged.
