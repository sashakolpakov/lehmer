# A dimension bound for the drop between consecutive ordinary returns

## One walk at the same prime

Take an $n$-bit prime $p$ and $x$ of order at least $n$. Put $m=\lfloor n/2\rfloor$. A step is $x^I-x^J$ modulo $p$ with independent uniform indices in $[0,m)$. Write $M_j$ for the return probability in $j$ independent steps and $A_j=m^{2j}M_j$ for the count. Repetitions are allowed. Put

~~~math
     q=\min\{j\ge1:(2j)^{2j}A_j\ge (2j)!\,m^{2j}\},
       \qquad \Delta_j=1-\frac{A_{j+1}}{m^2 A_j}.
~~~

**Theorem.** Along every sequence with $q/m\to0$, at each input there is a monic integer polynomial $G$ with unit constant term and $G(x)=0\bmod p$, of degree $r=O(q)$, such that

~~~math
 \boxed{\begin{aligned}
      \Delta_j &\ge(1-o(1))\frac{r}{2j}
                            &&(\sqrt{mq}\le j\le m),
      \\ \ln r &\gg (m/q)^{1/3}\ln(m/q).
 \end{aligned}}                                                       \tag{1}
~~~

The same $G$ works for the whole interval. One irreducible factor vanishing at $x$ has a nontorsion root $\alpha$ with $\ln M(\alpha)\le(2+o(1))q/m$, where $M(\alpha)$ is Mahler measure. The first line also holds up to $j\le C m$ for any fixed $C>0$.

For the [corrected disjoint and ordinary experiments](calibrating-disjoint-returns-by-ordinary-walks-at-every-harmonic.md#two-finite-experiments) this proves

~~~math
               N\lt R\left(\frac{r}{4h}\right)
                           \qquad(\sqrt{mq}\le h\le\sigma_0m),         \tag{2}
~~~

decreasing $\sigma_0$ if necessary. Indeed $h+\lceil128h^2/m\rceil\le 3h/2$ for this choice, so (1) and the right inequality in that comparison give (2). This improves the gain of order $1/h$ by a factor growing faster than any fixed power of $m/q$.

There is also a test requiring only **ordinary** counts at two adjacent linear lengths, after computing $q$. Set $B=2^{\lceil m/q\rceil}$. Uniform exponential growth of ordinary subset sums is equivalent to the following statement for some $\delta>0$ and every sufficiently large eligible input with $q\le\delta m$.

~~~math
         \boxed{\displaystyle B A_{m+1}\le (B-1)m^2 A_m.}             \tag{3}
~~~

The required drop is $\Delta_m\ge1/B$. Thus (1) settles this comparison whenever $r\ge3m/B$ on the indicated sequences. In particular, for an absolute $c>0$ the comparison holds throughout

~~~math
         \ln m\le (\ln2)m/q+c(m/q)^{1/3}\ln(m/q)
~~~

at sufficiently large inputs. Proving it without a restriction on $m$ remains open.

## A lift that retains the return probabilities

Write $L=\ln(m/q)$. The log binary support $S$ on our $m$ sites is $O(qL)$ by the [dissociated dimension estimate (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset) and the [binary Sauer bound](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments).

We give the details of the choice of lattice because we need control of the coefficient volume as well as the degree. Use the [lattice profile](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) of the kernel $\Lambda_w$ of evaluation at $x$ on integer polynomials of degree less than $w$. Put

~~~math
 B_w(t)=\min_{U\subseteq\Lambda_w}
                  ((w-\mathop{\mathrm{rank}}U)t+\ln\det U).
~~~

Here $U$ runs over sublattices, the determinant is covolume in the span, and $b_w(t)$ is the codimension of the largest-rank minimizer. At $u=\ln\sqrt2$, the profile estimates (1), (6), (7) give $B_m(u)\le48S$ and $b_w(u)\ll q$ for $w\ge m$. Indeed the latter bound is $4B_m(u)/\ln(m/B_m(u))$ and the argument only requires $B_m(u)=o(m)$ and $B_m(u)<\ln p$. Thus subadditivity and concavity give $B_{2m}(4L)\ll qL$.

As in the [choice of dimension for disjoint sets](a-strict-drop-at-every-sparse-crossing-of-disjoint-equal-sums.md#choosing-the-dimension-before-counting), take the first $t\ge4L$ with $b_{2m}(t)\ge m e^{-t/2}$. The right derivative is a step function with finitely many downward jumps, and the profile eventually reaches $\ln p$. Until this threshold the increase from $4L$ is at most $2m e^{-2L}=o(q)$. Since $\ln p\gg m$, the threshold exists and $B_{2m}(t)\ll qL$.

The codimensions decrease weakly with width from $m$ through $2m$ and are bounded by $O(q)$. They are positive since the profile is below $\ln p$. At some $m\le w<2m$ two consecutive codimensions agree at $r$. The equal-codimension argument for the profile gives a primitive integer polynomial $G$ of degree $r$ with $G(0)\ne0$. Its $w-r$ consecutive shifts span the minimizing lattice $U$ at $w$ over the integers. In particular

~~~math
    G(x)=0\bmod p,\quad
    m e^{-t/2}\le r\ll q,\qquad
                        \ln\det U\ll qL .                            \tag{4}
~~~

The minimizer at width $m$ and threshold $u$ embeds into $U$ by nesting, so it gives relations in $\mathbb Z[X]/(G)$. By [the support bound in any abelian group](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) the log binary support in that quotient is at most $2B_m(u)=o(m)$. Hence $G$ divides a nonzero signed polynomial. Comparing its extreme nonzero coefficients gives unit extreme coefficients for $G$ and we take it monic. Any irreducible factor reducing to zero at $x$ has a nontorsion root. Otherwise its order would be at least $n$, giving a positive rate on [a fixed fraction of the initial powers](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) at that root. This contradicts the support bound. Also $H=\ln M(\alpha)=o(1)$, since $\det U\ge\exp((w-r)H)$ by applying Jensen and Parseval to each successive monic multiple in orthogonalization.

### Repetitions in the lists

Write $M_j^G$ for the return probability of the same walk with powers of $X$ in $\mathbb Z[X]/(G)$. Uniformly for $1\le j\le C' m$ with any fixed $C'>0$,

~~~math
                   M_j^G\le M_j\le e^{o(r)} M_j^G .                  \tag{5}
~~~

The first inequality is reduction. For the second we need the following exact bound for the signed multiplicity vector $W$ of the two lists at the prime.

~~~math
              \mathbb E(\|W\|_2^2\mid\text{return})\le 2j .           \tag{6}
~~~

For a frequency $a$ put $z_i=\exp(2\pi\mathrm i a x^i/p)$ and $Y=|m^{-1}\sum_i z_i|^2$. Insert independent real angles $\theta_i$ into the phases by multiplying $z_i$ by $e^{\mathrm i\theta_i}$, and call the resulting function $Y(\theta)$. The uniform frequency mean of $Y(\theta)^j$ is exactly the unnormalized characteristic function of $W$ restricted to returns. Apply minus the ordinary Laplacian in $\theta$ at zero. Since $\nabla^2_{\rm sum} Y=2/m-2Y$, the negative Laplacian of $Y^j$ is at most $2jY^j$ by the product rule. This proves (6) by integration, including $j=1$.

By Markov at least half the returning pairs have $`\|W\|_2\le2\sqrt j`$. Pad to width $w$. Project $\Lambda_w$ orthogonally off the span of $U$ to a lattice $J$. Every sublattice of $e^{-t}J$ has covolume at least one, by lifting a basis and adjoining it to $U$. By the [stable Gaussian estimate (5)](the-sharp-lower-side-for-all-masked-differences-at-full-prime-width.md#counting-all-possible-algebraic-readings-of-a-modular-return), the log number of possible projections in this ball is $O(m e^{-t})=o(r)$ by (4). Indeed $2\sqrt j\le\lceil t\rceil\sqrt w$ eventually. Two vectors of the same projection have the same reading modulo $G$. Each reading has probability at most $M_j^G$, since the walk is a difference of independent identically distributed sums. Thus $M_j/2\le e^{o(r)}M_j^G$. The factor two is harmless since $r\to\infty$ by $H\to0$ and the degree bound below.

### The height at this particular crossing

On the character torus at $\alpha$, let $F_m(z)$ be the mean of $\exp(z\sum_{i<m}\Re\chi(\alpha^i))$. All integrated terms of its expansion into positive and negative slots are nonnegative. Keeping $q$ slots of each sign, using (5) and $r=O(q)$, gives

~~~math
       \ln F_m(z)
           \ge 2q\ln(mz/2)-2\ln(q!)+\ln M_q-o(q)
           \ge 2q\ln(mz/(2q))-o(q).
~~~

Here $M_q\ge e^{-2q}$ by the crossing. The [limiting pressure bound (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $\ln F_m(H)=o(mH)$. It holds at finite widths by supermultiplicativity, and convexity yields $\ln F_m(z)=o(mz)$ for $0<z\le H$. If $H\ge(1+\epsilon)2q/m$ along a subsequence, take $z=(1+\epsilon)2q/m$ for a contradiction. Thus $H\le(2+o(1))q/m$. The [degree estimate from angular energy (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives

~~~math
                  \ln r\ge\ln\deg\alpha\gg H^{-1/3}\ln(1/H).
~~~

This proves the second line of (1). Only the divergence of the degree as $H\to0$ was needed to absorb the factor two in (5), which also follows from finiteness at bounded degree and bounded measure.

## A Laplacian in the directions of the power columns

Let $v_i$ be the column of $X^i$ in the power basis of $\mathbb Z[X]/(G)$. Let $P$ be the orthogonal projection in $\mathbb R^m$ onto the intersection of the row space of $(v_0,\ldots,v_{m-1})$ with the orthogonal complement of the constant vector. Its rank $r'$ is at least $r-1$. We first show that

~~~math
                        \ell:=\max_i P_{ii}\ll qL/m .                \tag{7}
~~~

For $b\ge r$ let $D_b$ be the log volume of the first $b-r$ coefficient shifts of $G$. It equals $\tfrac12\ln\det(\sum_{i<b}v_i v_i^{\mathsf T})$. Indeed the column map from $\mathbb Z^b$ onto $\mathbb Z^r$ starts with the identity and the shifts form an integral basis of its kernel. To see the volume equality, complete the kernel basis by the first $r$ coordinate vectors. The resulting volume is one. Project these last $r$ vectors orthogonally off the kernel. On that complement the column map has volume multiplier $\sqrt{\det(\sum_{i<b}v_i v_i^{\mathsf T})}$ and sends the projected vectors to the standard basis.

The increments $D_b-D_{b-1}$ for $b>r$ are nonnegative and nonincreasing. Each is the log minimum coefficient norm of a monic real multiple of $G$ of degree $b-1$. Multiplication by $X$ gives a candidate for the next minimum. This also follows from the [Gram increment calculation](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment). By (4), $D_w\ll qL$, so at $b=\lfloor m/2\rfloor$ we have $D_b-D_{b-1}\ll qL/m$. In such a block the diagonal of the row projection at the last column equals $1-\exp(-2(D_b-D_{b-1}))$ by the determinant lemma. The same holds at the first column, since multiplication by $X$ has determinant of modulus one. This argument applies to any consecutive block by shifting all its columns together. Each site is an endpoint of some such block. The squared coordinate of a unit vector in the row space is bounded by this block projection diagonal, since restriction only decreases its norm. This proves (7).

### The derivative on the lifted torus

Integrate over Haar characters of $\mathbb Z[X]/(G)$, writing $z_i=\chi(X^i)$, $V=m^{-1}\sum_i z_i$, $Y=|V|^2$ and $d=1-Y$. Thus $M_j^G=\mathbb E Y^j$. In the phase coordinates used in (6) take $\mathcal L$ to be the sum of the second directional derivatives along an orthonormal basis of the range of $P$. Every direction comes from translating the torus, so the integral of each derivative vanishes. Direct differentiation gives

~~~math
 \begin{aligned}
     \mathcal L Y
         &=\frac2{m^2}\|Pz\|_2^2
                -\frac2m\sum_i P_{ii}\Re(z_i\bar V)
       \le -\frac{2r'}m+\frac2m(1+m\ell)d,
     \\ \|P\nabla Y\|_2^2&\le \frac4m d .
 \end{aligned}
~~~

Indeed $P$ kills constants, $\sum_i|z_i-V|^2=md$, and $\sum_i(1-\Re(z_i\bar V))=md$ with nonnegative summands. For the gradient use $|\Im(z_i\bar V)|\le|z_i-V|$.

Applying the product rule to $\mathbb E\mathcal L(Y^{j+2})=0$ now gives

~~~math
        r'M_{j+1}^G\le
                (1+m\ell+2(j+1))(M_j^G-M_{j+1}^G).                 \tag{8}
~~~

Throughout $\sqrt{mq}\le j\le 2Cm$ for fixed $C\ge1$ we have $qL=o(j)$, $r'=r(1+o(1))$, $r=o(j)$. Therefore (7)–(8) give $\ln(M_j^G/M_{j+1}^G)\ge(1-o(1))r/(2j)$.

It remains to preserve a one-step inequality when using (5). For fixed $0<\epsilon<1$ take $j'=\lceil(1+\epsilon)j\rceil$. By log convexity at the prime, (5) and summation of the lifted estimate,

~~~math
 \begin{aligned}
    (j'-j)\ln(M_j/M_{j+1})
       &\ge \ln(M_j/M_{j'})
        \ge \ln(M_j^G/M_{j'}^G)-o(r)
       \\ &\ge \tfrac12 r\ln(1+\epsilon)-o(r).
 \end{aligned}
~~~

Taking the lower limit and then $\epsilon\downarrow0$ proves the first line of (1) since $r/j\to0$. This step uses a comparison error small relative to the dimension, even if the dimension is a vanishing fraction of the time.

In fact the same argument yields

~~~math
                  \Delta_j\gg\frac r{j+q\ln(m/q)}
                           \qquad(1\le j\le C m).
~~~

Take $j'=2j+\lceil qL\rceil$. Throughout this interval (7)–(8) give a log drop at least a constant times $r/(j+qL)$ at every lifted step, using $r=O(q)$. The sum is $\gg r$, so the $o(r)$ comparison cost in (5) is absorbed. Divide by $j'-j$ and use $r/(j+qL)=o(1)$. Likewise the sharper bound $\Delta_j\ge(1-o(1))r/(2j)$ in (1) holds whenever $j/(qL)\to\infty$ and $j\le Cm$, by the shorter secant used there.

## The single comparison at time equal to the width

To prove the equivalence in (3), uniform exponential growth forces $q\gg m$ as in the [factorial criterion](the-second-order-cost-of-disjoint-lists-at-one-integer.md#a-test-using-integer-counts). Conversely suppose growth fails. Use the [short prefix sequence and Gaussian estimate (15)](calibrating-disjoint-returns-by-ordinary-walks-at-every-harmonic.md#why-the-exponentially-small-improvement-suffices). Here the degree $D_0$ is at most $\ln n$, $H\to0$, $2q/m\sim H$ and $1/H=o(\ln m)$. We use the full time $m$ for the ordinary walk. The transfer by norms holds through $m+1$, since $D_0\ln(2m+2)+mH=o(n)$.

In that Gaussian calculation take $l=\lfloor 7m/8\rfloor$. Its parameter $16l/m$ is bounded, and the argument there gives

~~~math
         \ln M_l\le -mH+
               O\left(m\sqrt H\, e^{-2l/(mH)}+\ln m\right).
~~~

The lower bound $\ln M_{m+1}\ge-mH-O(D_0\ln(4m))$ follows by norm packing. Hence

~~~math
          \Delta_m\le\frac{\ln M_l-\ln M_{m+1}}{m+1-l}
               \ll\sqrt H\, e^{-(7/8+o(1))m/q}
                   +\frac{D_0\ln(4m)}m
               =o\left(2^{-\lceil m/q\rceil}\right).
~~~

This contradicts (3). More generally, fixing any $0<\kappa<1$ and using $l/m$ tending to a constant strictly between $\kappa$ and one gives an equivalent test with threshold $\exp(-\kappa m/q)$. The result (1) supplies the threshold $r/(3m)$ on all sequences of small crossings. It leaves the case of degrees below $`3m\,2^{-\lceil m/q\rceil}`$ in (3) unresolved.

## Only two integers are needed

We can remove the search for the first crossing entirely. Given $m$, compute just $A_m$ and $A_{m+1}$. Put

~~~math
           K=\min\{k\ge1:16^m A_m^k\le m^{2mk}\}.
~~~

This is finite for $m\ge2$ since $M_m\le M_1=1/m$. Uniform exponential growth is equivalent to the existence of an absolute $K_0$ such that at every sufficiently large eligible input with $K\ge K_0$,

~~~math
          \boxed{\displaystyle
              2^K A_{m+1}\le(2^K-1)m^2 A_m.}                       \tag{9}
~~~

There is an absolute $c>0$ for which we prove (9) throughout

~~~math
                 m\le 2^K\exp(c K^{1/3}\ln K)                       \tag{10}
~~~

for sufficiently large $K$. More precisely, a sequence violating (9) with $K\to\infty$ must have a polynomial at the same multiplier as in (1) with

~~~math
                \exp(c K^{1/3}\ln K)\le r<3m\,2^{-K} .
~~~

Indeed $K=\lceil4(\ln2)m/(-\ln M_m)\rceil$. Along $K\to\infty$ we must have $q\le m$, since otherwise $M_m<(2m)!/(2m)^{2m}$ is exponentially small. By minimality, $M_m\le M_{q-1}\le\exp(-2q+O(\ln(2q)))$, and $q\to\infty$ since $M_j\le1/m$ for $j\ge1$. Hence $m/q\gg K$. This proves (10) from (1), decreasing $c$ to absorb the factor three. Uniform growth bounds $K$ by forcing $q\gg m$.

Conversely suppose growth fails. Use the same sequence as for (3), now taking $l=\lfloor49m/50\rfloor$. The Gaussian bound on $M_l$ and the packing lower bound give

~~~math
        -\ln M_m\sim mH,\qquad K\sim4(\ln2)/H,\qquad
        \Delta_m\ll\sqrt H\,e^{-(49/25+o(1))/H}
                         +\frac{D_0\ln(4m)}m .
~~~

Since $4(\ln2)^2<49/25$ and $1/H=o(\ln m)$, this is $o(2^{-K})$, contradicting (9). The choice of $16$ makes both comparisons integer inequalities and leaves a strict margin between the two exponents. The unresolved range is $m$ beyond (10).
