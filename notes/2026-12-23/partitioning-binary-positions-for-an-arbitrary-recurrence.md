# Partitioning binary positions for an arbitrary recurrence

The [rank estimate for a single unit](../2026-12-22/a-rank-term-above-the-measure-on-every-slow-mask.md) uses packets of residues chosen according to degree loss under powering. Different factors of a polynomial can require incompatible packets. Instead we use the Kadison–Singer partition theorem on the circle. One partition works for every time shift of a stable recurrence. This gives a rank term for the entire simultaneous output in the [one-multiplier test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md).

## Results

Let $F$ be any monic integer polynomial of positive degree $D$ with constant term $\pm1$. Put $h=\ln M(F)$. For a finite set $I$ of nonnegative integers let $`S_F(I)`$ be the natural logarithm of the number of distinct binary sums of $X^j$ for $j\in I$, taken modulo $F$ over the integers. Let $`R_F(I)`$ be the dimension over the rationals of the space of linear forms on the bits determined by the output. In particular it is at least the rank of the powers in $\mathbb Q[X]/(F)$. Write $`S_F(m)`$ for the full interval of length $m$.

**Theorem.** Even for reducible polynomials and repeated roots,

~~~math
             \boxed{\displaystyle
     S_F(I)\ \ge\ |I|h+(\ln2-h)R_F(I)\qquad(0\le h\le 1/400).}         \tag{1}
~~~

For all $m\ge D$ and sufficiently small positive $h$,

~~~math
 \boxed{\displaystyle
    S_F(m)\ge mh+D\left(\ln\min\left\{\frac mD,\,
          \frac1{h\ln^3(e/h)}\right\}-O(1)\right).}                  \tag{2}
~~~

In particular the correction grows as $(1-o(1))D\ln(1/h)$ if $m/D\ge1/h$. More precisely the proof gives a bound for any number of disjoint independent sets on any mask.

**Consequence at a successful input.** Write $P$ for the ordinary lifted polynomial in the fixed-cutoff test, $d=\deg P$, $H=\ln M(P)$, $\lambda=(\ln2)/150$, $`Q_t=\prod_{i\le t}P(X^i)`$, $D=dt(t+1)/2$. At every success with $t\ge2$ and word length $B$ we have

~~~math
 \boxed{\displaystyle
     (\lambda-tH)B\ge \ln Y_t-BtH
          \ge \frac{\ln2-1/400}{12}\,D .}                            \tag{3}
~~~

If $tH\le1/400$ the coefficient on $D$ improves to $\ln2-tH$. If $tH\to0$ then (2) holds for $`\ln Y_t`$ with $m=B$ and $h=tH$. There is no condition on quotients of distinct roots of $P$. Unlike the separate requirements of a rank bound and a measure bound, (3) adds the rank cost above the full measure cost. In particular an input approaching the threshold $tH=\lambda$ must use a diverging number of bits per independent direction.

## Splitting a weighted Fourier system

Use normalized measure on the circle and write $`e_n(z)=z^n`$. Choose a measurable $0\le w\le1$ with $\epsilon=\int w>0$. For $C\subseteq\mathbb Z$ let $`S_C`$ be the frame operator of $`(\sqrt w e_n)_{n\in C}`$, that is, the sum of the rank-one outer products on $L^2$. Thus $`S_{\mathbb Z}`$ is multiplication by $w$. If $`S_C\le b\,\mathrm{Id}`$ with $b>0$, there is a partition $`C=C_1\sqcup C_2`$ with

~~~math
                 \|S_{C_j}-S_C/2\|\le\sqrt{2b\epsilon}+\epsilon.      \tag{4}
~~~

Here and below operator norms use the Hilbert space norm. For a finite family use [Marcus, Spielman and Srivastava, Theorem 1.4](https://arxiv.org/pdf/1306.3969#page=3). On two copies of its finite span, independently put each vector in one copy or the other with equal probability, scaled by $\sqrt{2/b}$. The expected frame operator is $`S_C/b`$ on each copy. Add deterministic vectors separately in each copy to fill the difference to the identity, splitting eigenvalues so each squared norm is at most $2\epsilon/b$. The theorem gives a realization with frame operator bounded by $(1+\sqrt{2\epsilon/b})^2$ times the identity. Subtracting the deterministic contributions gives the upper half of (4) in both copies, hence also the lower half by addition. For a countable family pass to a subsequence of finite partitions stabilizing at each index. Every quadratic form passes to the limit by the summable bound from Parseval.

For a power of two $a$ with $a\epsilon\le1/256$, iterating gives a partition of the integers into $a$ classes such that

~~~math
                \|S_C-S_{\mathbb Z}/a\|\le16\sqrt{\epsilon/a}
                             \quad\text{for every class }C.           \tag{5}
~~~

At the stage with $l$ classes the bound implies $`S_C\le(2/l)\mathrm{Id}`$. At the next split the error is at most $(8+2)\sqrt{\epsilon/l}+\epsilon\le16\sqrt{\epsilon/(2l)}$. The initial error is zero.

## A partition for all shifts of a recurrence

Let $T$ be a real matrix of spectral radius below one, invertible with $`|\det T|=b=e^{-h}<1`$, and let $v$ be cyclic. Write $`f(z)=\sum_{j\ge0}\langle u,T^j v\rangle z^j`$ for arbitrary real $u$. Use the Blaschke product $\Theta$ whose zeros are the conjugates of the eigenvalues of $T$, with algebraic multiplicity, normalized to have $\Theta(0)=b$. We need two facts about boundary integrals, with $dm$ normalized circle measure,

~~~math
 \boxed{\begin{aligned}
   \int g(\Theta)|f|^2\,dm&=\|f\|_2^2\int g\,dm,
   \\ \int g(\Theta)\,dm&=\int g(\zeta)\frac{1-b^2}{|1-b\zeta|^2}\,dm(\zeta).
 \end{aligned}}                                                       \tag{6}
~~~

The first identity follows since $f$ is orthogonal to $\Theta H^2$. Indeed the coefficients of $f$ are linear combinations of sequences $\binom jk\alpha^{j-k}$ for eigenvalues $\alpha$ and $k$ below their algebraic multiplicities, by Jordan form. The corresponding inner products test derivatives at $\bar\alpha$. Thus $f$ is orthogonal to $\Theta^l f$ for every integer $l\ge1$. The second identity follows by the mean value property on $\Theta^l$. These Fourier coefficient identities prove both formulas for bounded measurable $g$. The first is unchanged with $z^m f$ in place of $f$ for any integer $m$.

We construct colors $C$ of the integers such that every one satisfies

~~~math
        \sum_{j\ge0,\ m+j\in C} |\langle u,T^j v\rangle|^2
           \ge \kappa\sum_{j\ge0}|\langle u,T^j v\rangle|^2
                   \qquad(m\in\mathbb Z,\ u\text{ arbitrary}).        \tag{7}
~~~

**Two colors.** For $h\le1/400$ take the arc $`J=\{e^{i\theta}:|\theta|<\pi/25\}`$ around one and let $w$ be the indicator that $\Theta$ is outside $J$. By the second identity in (6), integrating the Poisson kernel,

~~~math
      \epsilon=\frac2\pi\arctan\left(\frac{1-b}{1+b}
                              \cot\frac\pi{50}\right)
                     \le\frac{50h}{\pi^2}<0.013 .
~~~

Here $(1-b)/(1+b)=\tanh(h/2)$. By (4) with frame bound one, for functions supported where $w=1$, the proportion of squared Fourier norm on each color is between $1/2-\sqrt{2\epsilon}-\epsilon$ and $1/2+\sqrt{2\epsilon}+\epsilon$. In particular both bounds lie in $[0.32,0.68]$.

Normalize $g=z^m f$ to norm one. Its part $`g_1=wg`$ has squared norm $24/25$ by (6). Let $\Pi$ be the Fourier projection onto one color. For the unit vector $`u_1=g_1/\|g_1\|`$ put $`c=\|\Pi u_1\|^2\ge0.32`$. The unit vector $`\Pi u_1/\sqrt c`$ has inner product $\sqrt c$ with $`u_1`$. Since $`g-g_1`$ is orthogonal to $`u_1`$,

~~~math
                \|\Pi g\|\ge\sqrt{24c/25}-\sqrt{(1-c)/25}
                        \ge\sqrt{24(0.32)/25}-\sqrt{0.68/25}.
~~~

Its square exceeds $0.15$. This proves (7) with $\kappa=0.15$.

**Many colors.** Take $`w=|1-b\Theta|/(1+b)`$ and put $`I_b=\int |1-b\zeta|^{-1}dm(\zeta)\ll\ln(e/h)`$ for $`0<h\le1/400`$. This last bound follows by comparison with $`(h+|\theta|)^{-1}`$ for $-\pi\le\theta\le\pi$. By (6),

~~~math
       \epsilon=(1-b)I_b,\qquad
       \int |z^m f|^2/w\,dm=(1+b)I_b\|f\|_2^2.
~~~

Test (5) against $z^m f/\sqrt w$. The proportion of squared Fourier norm of $z^m f$ on each color is at least $`1/a-16\sqrt{\epsilon/a}(1+b)I_b`$. Thus there is an absolute $`c_0>0`$ such that (7) holds with $\kappa=1/(2a)$ for every dyadic number of colors

~~~math
                     a\le c_0/(h\ln^3(e/h)).                         \tag{8}
~~~

Indeed this makes $a\epsilon\le1/256$ and $`16\sqrt{a\epsilon}(1+b)I_b\le1/2`$ upon decreasing $`c_0`$.

## From sampling to binary sums on each color

Write $`Q=\sum_{j\ge0}T^j vv^{\mathsf T}(T^j)^{\mathsf T}`$ for the full Gramian. It is positive definite by cyclicity. Since $Q-vv^{\mathsf T}=TQT^{\mathsf T}$, the determinant lemma gives

~~~math
                         v^{\mathsf T} Q^{-1}v=1-b^2 .
~~~

Fix a color and an index $m$ in that color. Let $`Q_m`$ be the corresponding sum over just the indices in (7), including zero relative to $m$. Then $`Q_m\ge\kappa Q`$ and

~~~math
                   l=v^{\mathsf T}Q_m^{-1}v\le(1-b^2)/\kappa .
~~~

There is a representation of $v$ by the **strictly later** columns $T^j v$ in this same relative list, with sum of squared coefficients $l/(1-l)$. Indeed their Gramian is $`Q_m-vv^{\mathsf T}`$, so the minimum norm solution has squared norm $`v^{\mathsf T}(Q_m-vv^{\mathsf T})^{-1}v=l/(1-l)`$. The right side is at most $1/29$ for two colors by $1-b^2\le2h\le1/200$ and $\kappa=0.15$. In (8) decrease $`c_0`$ so that $4ah\le1/30$, giving the same bound.

Multiply each representation by $T^m$ and move its terms to the left. On the ordered nonnegative positions of the color this gives an infinite lower triangular matrix $A$ of relations with diagonal one. In each column the sum of squares strictly below the diagonal is at most $1/29$. Use [triangular rounding (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) on initial sections, since $`1/29<211/5000-1/128^2`$. For any numbers $`|y_j|\le1/500`$ on these positions it gives signs $`\sigma_j`$ with $\sigma-y=Au$, $`\|u\|_\infty\le300`$, by a diagonal subsequence. Each finite row equation passes to the limit. Consequently

~~~math
                 \sum_{j\ge0,\ j\in C}\sigma_j T^j v
                     =\sum_{j\ge0,\ j\in C} y_j T^j v.
~~~

Indeed each column gives zero, and absolute convergence follows since the absolute row sums are $O(j+1)$ and $`\|T^j\|`$ decays exponentially.

The sign sums thus have interior by (7) at $m=0$, so the compact set of binary sums on the whole color has positive volume by translation and scaling. Its tail starting at index $N$ lies in $T^N$ of a fixed bounded set. Covering by the translates from prefixes shows that the number of distinct binary sums through index $N-1$ on that color is at least $`c_C e^{Nh}`$ for some $`c_C>0`$ independent of $N$.

For $F$ of positive log measure take the real space of the contracting roots, with Taylor coordinates through one less than each multiplicity and conjugate symmetry. Let $T$ act by multiplication by $X$ and $v$ be the constant one. Interpolation gives cyclicity, and $`|\det T|=e^{-h}`$ by the unit constant term. Distinct images give distinct remainders. Thus on each color the log of the number of remainders is at least $`Nh-O_{F,C}(1)`$.

## Keeping the linear labels

We first deduce a partition statement for **each finite mask** $J$. There is a partition $`J=J_1\sqcup\cdots\sqcup J_a`$ with

~~~math
                        \sum_{i=1}^a S_F(J_i)\ge a |J|h .            \tag{9}
~~~

Indeed take one color in $[0,N)$ and for a uniform choice of a distinct remainder take its first binary representation in lexicographic order. On any subset of the positions its restriction is the first representation of the partial remainder, since otherwise one could improve the full representation. Apply the entropy chain rule in the original order to the intersections with all translates of $J$. Each retained bit contributes at least its entropy conditional on all previous bits. Each position occurs $`|J|`$ times, so the sum of the log counts over the intersections is at least $`|J|(Nh-O_{F,C}(1))`$. Sum over colors. There are at most $N+\max J$ relevant translates for nonempty $J$. Translating back preserves equality of remainders since $X$ is a unit modulo $F$. Extend any clipped partition arbitrarily to $J$, which can only increase the individual log counts. Take the largest possible sum for $J$ and send $N$ to infinity. This proves (9) without requiring periodic colors.

For the original mask $I$, take a rational basis of the linear labels determined by its output. Use as vectors $`v_i`$ the columns of this label matrix. On binary words their sums determine the remainder, since the remainder coordinates are themselves labels. Conversely the remainder determines these sums. The same equivalence holds on subsets by setting the other bits to zero.

Reserve disjoint independent sets of these columns, one of size $`b_j`$ for each internal vertex $j=1,\ldots,a-1$ of a complete binary tree, numbered in order of increasing depth. Apply (9) to the unused positions for the $a$ leaves. At each internal vertex add the cube of its reserved columns to the two child sets. By the [independent cube inequality (8)](../2026-12-22/a-rank-term-above-the-measure-on-every-slow-mask.md#keeping-one-cube-at-each-addition), the resulting size is at least $`2^{b_j}`$ times the geometric mean of the child sizes. Thus

~~~math
      S_F(I)\ge |I|h+
        \sum_{j=1}^{a-1}\left(2^{-\lfloor\log_2 j\rfloor}\ln2-h\right)b_j .
                                                                         \tag{10}
~~~

For $a=2$ reserve a basis. This proves (1), also immediate at $h=0$ from independent bits. For (2) take $a$ the largest power of two at most $`\min(m/D,c_0/(h\ln^3(e/h)))`$ for sufficiently small $h$. Each block of $D$ consecutive columns is independent by the power basis and invertibility of $X$. Use $a-1$ such blocks to obtain a correction $D(\ln a-(a-1)h)$, proving (2).

## Back to every successful input

At any success the [exact collision criterion (5)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives $`\ln Y_t=S_{Q_t}(B)`$, with $D\le B/150$ and $`tH<\lambda`$. This proves the conclusions for $tH\le1/400$.

First suppose squaring preserves the degree of a root $\alpha$ of $P$. Let $`P_2`$ be the minimal polynomial of $\alpha^2$, with log measure $2H$. Put $r=\lfloor t/2\rfloor$ and

~~~math
       F=Q_r\prod_{\substack{i\le t\\ i\ {\rm odd}}} P_2(X^i).
~~~

All these factors are pairwise coprime by the different absolute heights $H/(id)$ and $2H/(id)$, since $i$ in the second group is odd. We claim

~~~math
             2 S_{Q_t}(B)\ge S_{Q_t}(2B)
                              \ge S_{Q_r}(B)+S_F(B).                 \tag{11}
~~~

The first bound is concatenation. For the second, interlace two length-$`B`$ words $u(X^2)+Xv(X^2)$. The even strides determine the two residues modulo $`Q_r`$ separately. Take one representative for each residue of $v$ there, so that it can be recovered and subtracted. For odd $i$ the squares of the roots of $P(X^i)$ are precisely the roots of $`P_2(X^i)`$ without repetition. Thus the remaining word is read modulo $F$. This proves (11).

Now $`rH\le\lambda/2<1/400`$ while $`\ln M(F)=(2t-r)H\le2\lambda<1/50`$. The [ordinary volume estimate](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) applies to all the contracting roots of $F$ together as above, giving $`S_F(B)\ge B(2t-r)H`$. Apply (1) to $`Q_r`$ and use (11). The rank correction is at least $(\ln2-1/400)d r(r+1)/4$. Since $r(r+1)/(t(t+1))\ge1/6$ for $t\ge2$, (3) follows.

Finally if squaring loses degree, the relative degree is two and $`P(X)=P_2(X^2)`$. Iterate to write $`P(X)=P_*(X^e)`$ with $e$ a power of two, the log measure unchanged, $`\deg P_*=d/e`$, and squaring degree preserving for $`P_*`$. The process terminates by degree descent. Since $B$ is a power of two and $e\le d\le B$, it divides $B$. All the simultaneous factors now use $X^e$. The $e$ residue classes are independent copies of the problem with $`P_*`$ at length $B/e$ by polynomial division. Summing the just-proved bound gives (3) in full.

These estimates do not rule out an unbounded number of strides when the degree is small in comparison with the available width.

## Locating the first success from the degree records

Let $`h_d`$ be the least positive log measure of an algebraic unit through degree $d$. For $t\ge2$ define

~~~math
    M_t=\min_{d\ge2,\ t h_d<\lambda}
                  \frac{dt(t+1)}{2(\lambda-t h_d)} .
~~~

Put $`M_t=\infty`$ for an empty set. Otherwise the minimum is attained since the displayed quantity grows at least linearly in $d$. Let $`B_t`$ be the first dyadic width at which $t$ passes the fixed-cutoff test, again using infinity if necessary. With absolute constants,

~~~math
                   \boxed{\displaystyle
                c M_t\le B_t\le C M_t\ln M_t .}                      \tag{12}
~~~

In particular both are finite at precisely the same indices. For the lower bound use (3) with $c=(\ln2-1/400)/12$ and $`h_d\le H`$. For the upper bound take a minimizing degree and a unit attaining $`h_d`$. At any dyadic width $B\ge\max(d,t,512)$ with $`B\ge M_t\ln(8B)`$, the [packing construction (4)](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#a-strict-margin-at-every-passing-input) gives a passing input. Taking the next dyadic width at or above a large absolute constant times $`M_t\ln M_t`$ suffices. The factor $d$ in the numerator of $`M_t`$ is paid even when the height margin $`\lambda-t h_d`$ is arbitrarily small.

There is also a comparison for the **difference** of the [Abel means](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-two-abel-kernels) of the actual counts. Put $g(u)=e^{-u}(1-e^{-u})$. If infinitely many $`M_t`$ are finite, then

~~~math
            A(s)-A(2s)\sim
                  \sum_{t\ge2}g(s\log_2 M_t)\qquad(s\downarrow0).     \tag{13}
~~~

To check even very sparse first appearances, write $`l_t=\log_2 M_t`$, $`m_t=\log_2 B_t`$. By (12), $`|l_t-m_t|\ll\ln(2+l_t)`$. By the degree lower bound the number with $`l_t\le x`$ is $O((1+x)^3)$, since a minimizing degree is at most $2^x$ and $`t<\lambda/h_d`$. Thus the terms with $`l_t>s^{-2}`$ on either side are $o(s)$ by exponential decay. On the remaining range the logarithmic derivative of $g$ is bounded in absolute value by $1+1/u$. Hence for $`l_t\ge L`$ with $L$ large, the absolute logarithm of the ratio of corresponding terms is bounded by

~~~math
              O\left(s\ln(2+s^{-2})+\frac{\ln L}{L}\right).
~~~

The finitely many earlier terms, including the possible $t=1$ contribution, are $`O_L(s)`$. The sum on the right divided by $s$ tends to infinity by retaining arbitrarily many fixed terms. The representation of the left side as a sum over first appearances follows from monotonicity. Let $s$ tend to zero and then $L$ tend to infinity to prove (13). If only finitely many $`M_t`$ are finite, both sides are $O(s)$ instead. The comparison does not supply an upper bound below $1/4$.
