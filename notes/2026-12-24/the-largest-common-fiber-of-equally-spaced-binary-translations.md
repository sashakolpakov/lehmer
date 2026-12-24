# The largest common fiber of equally spaced binary translations

## One arithmetic progression of ordinary shifts

Fix an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$. Let $2\le b\le n$, $L=b\lfloor n/b\rfloor$, $q=2^b-1$ and $M=2^L-1$. For $0\le A\le M$ let $f(A)$ be the sum of the first $L$ powers of $x$ selected by the bits of $A$, starting at power zero. Form the vector

~~~math
       \Phi_b(A)=
       \left(f(A),\quad
         f((A+jM/q)\bmod M)_{1\le j\lt q}\right).
~~~

The shifts act on the ordinary integers. In the shifted coordinates take the representatives in $[0,M)$, and in coordinate zero keep $A$ itself. Write $T$ and $`U_b`$ for the largest fiber sizes of $f$ and $`\Phi_b`$ respectively. Put

~~~math
    a=\ln(2^L/T),\qquad R_b=\ln(2^L/U_b),\qquad
    S=\ln|\mathop{\rm im} f|,\qquad \gamma=bqS/L .
~~~

The parameter $a$ also depends on $b$ through $L$. We prove a test involving **one fixed** $b$ and no search over the step sizes. Uniform exponential growth of ordinary binary sums is equivalent to the existence of an integer $b\ge2$ for which at every sufficiently large input

~~~math
          \boxed{\displaystyle R_b\le \tfrac12 q a}
     \qquad\text{or equivalently}\qquad
          2^{L(q-2)}U_b^2\ge T^q.                                  \tag{1}
~~~

It suffices to require this on a proportion tending to one of the primes along arbitrarily large bit lengths and only at orders in $(\sqrt p,(p-1)/2]$. This assertion remains open. The proof gives the following bounds on the range in which (1) might fail.

**Finite estimates.** Let $d$ be the largest number of sites among the first $L$ on which all binary sums are distinct. With absolute constants, for $L\ge2(b+4)$,

~~~math
 \boxed{\begin{aligned}
  R_b+q\ln2 &\gg \min(qd,L/b),
  \\ a\le R_b &\le qS,\qquad R_b\ll
              \frac{L}{b}\big(1+\ln(1+\gamma)\big).
 \end{aligned}}                                                     \tag{2}
~~~

The [refined estimate (8)](#a-coefficient-of-one-for-many-translations) gives a coefficient of one in the logarithmic upper bound as the argument grows. In particular (1) holds whenever $\gamma$ exceeds a sufficiently large absolute constant. Indeed $S\le96a$ by the [largest atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). If $`L<2(b+4)`$, use $a\ge\ln2$ by exposing the units bit and $`R_b\le L\ln2`$. Then $q\ge2L$ for sufficiently large $b$, and the finitely many remaining parameters have bounded $\gamma$. For comparison the lower bound in (2) can use $d\gg S/\ln\ln\ln L$ by the [rank estimate](the-dissociated-rank-and-height-ratios-on-one-algebraic-line.md#the-bound-at-every-multiplier).

**A transition on long reductions.** Suppose $x$ is the reduction of a nontorsion algebraic unit of degree $D$ and log Mahler measure $H$ with

~~~math
              H\to0,\qquad D\ln(6n)=o(nH).
~~~

Then for an absolute $c>0$, uniformly even for varying $b$ with $bqH\le c$,

~~~math
                  R_b=(1+o(1))qLH,\qquad a\sim S\sim LH.             \tag{3}
~~~

Consequently the first $b$ passing (1) satisfies $b2^b\asymp1/H$. The number of shifts needed has order $1/(H\ln(1/H))$. In particular all fixed numbers of shifts in this family give asymptotically the full sum of the individual log losses on such a sequence.

## Two pairs of paths isolate each coordinate

Fix frequencies $`y_j`$ in the prime field and write $`D_y(z)=1-\cos(2\pi yz/p)`$. We adapt the [binary carry argument](the-number-of-binary-checksums-with-a-large-fiber.md#a-fourier-estimate-in-one-bin) to the $q$ labels. Temporarily count every tuple of representatives in $[0,M]$ of a cyclic progression of step $M/q$ modulo $M$, allowing either representation of zero. This contains our experiment. Its normalized Fourier sum has weight $2^{-L}$ per tuple. The enlarged collection is invariant under cyclic permutation of labels.

Choose an anchor label, initially zero. To the $L$ bits of the anchor add the fixed $L$ bits of $jM/q$ with one cyclic carry for each $`1\le j<q`$. Each bit matrix has rows indexed by incoming carry vectors and columns by outgoing carry vectors. For each of the two anchor digits put one half the phase of the resulting $q$ output digits in the corresponding entry, adding entries when necessary. At site $i$ the phase is

~~~math
      \exp\left(\frac{2\pi {\rm i}}p
                  \sum_{j\lt q} y_j x^i\,(\text{output digit }j)\right).
~~~

The normalized Fourier sum is the trace of the product. Indeed the cyclic carry in each addition is uniquely specified by the anchor and the output, since the initial carry times $M$ is the anchor plus the fixed addend minus the output. The two possibilities when the ordinary sum is $M$ give precisely the two allowed representatives. Every bit matrix has maximum absolute row sum at most one.

Use a block of $w=b+4$ bits consisting of $b+2$ low bits and two high bits starting at site $i$. Write $B=2^{b+2}$. In a fixed incoming row, let $`m_j`$ be the integer formed by the low bits of addend $j$ and $`c_j`$ its incoming carry. The $L$ bits of the addend repeat the $b$-bit pattern of $j$. Thus $`m_j=\lfloor B z_j/q\rfloor`$ with the $`z_j`$ a permutation of $1,\ldots,q-1$, obtained by rotating the pattern. The thresholds

~~~math
                      h_j=B-m_j-c_j
~~~

are interior and separated by at least three, since $B/q>4$. In changing the low anchor bits from $`h_j-1`$ to $`h_j`$ the only changed carry into the high pair is that of label $j$.

Make this comparison twice. Choose the two high anchor bits so the high output pair of $j$ before the change is first the number $0$, then the number $1$. The respective changes at $j$ are $0\to1$ and $1\to2$. Within each comparison the two paths have the same final carry vector, because the high pair does not overflow. The lower contributions are identical in the two comparisons, and all other high outputs stay unchanged within each comparison. The two increments of the Fourier argument in prime-field units therefore differ by

~~~math
                          y_j(2-x)x^i .
~~~

All four paths used per label are disjoint across labels.

Two unit phases whose ratio has argument $2\pi t/p$ lose at least $`D_1(t)/2`$ in the triangle inequality. Also $`D_1(t)+D_1(u)\ge D_1(t-u)/2`$ by the squared chord inequality. Each path has weight $2^{-w}$. Thus the maximum absolute row sum of the block is at most

~~~math
      \exp\left(-2^{-w-2}\sum_{1\le j\lt q}D_{y_j}((2-x)x^i)\right).
~~~

Take disjoint blocks for each residue of $i$ modulo $w$. The trace in absolute value is bounded by $2^{q-1}$ times the product of the block norms for each residue. Take the geometric mean over residues and then over choices of the anchor. Fourier inversion and the upper bound by the enlarged count now give

~~~math
    \frac{U_b}{2^L}\le 2^{q-1}
        \left(\mathbb E_y
         \exp\left[-\lambda
           \sum_{b+2\le i\le L-2} D_y(x^i)\right]\right)^q,
  \qquad 0\lt\lambda\le \frac{(1-1/q)2^{-w-2}}{w} .                  \tag{4}
~~~

Here $x\ne2$ allows the change of frequencies by $2-x$. When $x=2$, the first coordinate already has fibers of size at most two since $`2^L<2p`$. This proves the lower bound of (2) in that case without (4).

## The loss on the Fourier side

Write $I=[b+2,L-2]$ for the integer interval in (4), of size $L-w+1\ge L/2$. Choose a dissociated set $J$ of $d$ sites at width $L$. For $`-L<h<L`$ use the sets $(J+h)\cap I$. Each is dissociated since translation scales the powers by a unit. Each site in $I$ occurs $d$ times. For any dissociated set $E$ and $0\le u\le1/2$,

~~~math
    \mathbb E_y\exp\left(u\sum_{i\in E}
                        \cos(2\pi y x^i/p)\right)
                          \le \exp(Cu^2 |E|).
~~~

Indeed replace every exponential by $1+u\cos(2\pi y x^i/p)$ at multiplicative cost $e^{Cu^2}$ per term. The average of the product of the linear factors is one by dissociation. Apply Hölder to the $2L-1$ translates with $u=(2L-1)\lambda/d$. The log expectation in (4) is at most

~~~math
               -\lambda |I|+C(2L-1)\lambda^2 |I|/d .
~~~

Take $\lambda$ a sufficiently small absolute constant times $\min(d/L,1/(bq))$. This proves the lower estimate of (2).

On the reductions in (3), $bqH\le c$ implies $b=O(\ln n)$, $L\sim n$ and $`|I|\sim L`$. The embedding bound gives $S\le LH+D\ln(1+2L)=LH+o(LH)$, excluding $x=2$. Use $\lambda=H$ in (4) for small enough $c$. By the [pressure estimate on a long reduction](a-sharp-transition-for-the-weighted-middle-power.md#the-sharp-law-on-a-long-reduction), the log expectation in (4) is $-LH+o(LH)$. Explicitly, the linear factors with coefficient $H$ count signed returns with weight $H/2$ at each occupied site. These returns lift exactly by the norm bound $`L^D e^{LH}<p`$. The resulting signed sum is at most the full one on $L$ sites and its logarithm is $o(LH)$ by the [limiting pressure bound](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). The replacement cost is $O(LH^2)$. This gives $`R_b\ge(1-o(1))qLH`$ as $LH\to\infty$. Fourier inversion for the ordinary reading gives $a\ge(1-o(1))LH$ by the same argument, using

~~~math
              |\cos(\theta/2)|
                    \le \exp(-(1-\cos\theta)/4).
~~~

Always $a\le S$, $`a\le R_b`$ and $`R_b\le qS`$ by counting coordinates. This proves (3).

## Compressing the vector of carries

Here we prove the last inequality of (2). The key point is that the $q$ translated readings can have a common fiber much larger than suggested by multiplying their individual peak probabilities. We construct many anchors for which **a small set of the labels determines the entire vector**.

Put $t=1+\ln(1+\gamma)$. We can assume $t/b$ sufficiently small and $b$ sufficiently large, since $`R_b\le L\ln2`$. Use a deviation $\Delta=10\sqrt{bt}$. There are at least

~~~math
                        2^L\exp(-C Lt/b)                              \tag{5}
~~~

anchors such that every cyclic window of $b$ bits has at most $b/2-\Delta$ ones.

To see this, concatenate independent blocks of length $b$. Within one block use independent bits with probability $\rho=1/2-3\Delta/b$ of a one. We may take $\rho\ge1/4$. With probability at least $1/2$ every prefix has weight within $\Delta/2$ of its mean. Indeed stop the centered partial sums at the first violation. The expected squared final sum is at least the expected squared stopped sum on the event of a violation by independence of the remaining increments. The final variance is at most $b/4$, giving failure probability at most $b/\Delta^2$. Every suffix of a good block is then within $\Delta$ of its mean, enough for every crossing window. Each good block has probability at most $2^{-b}\exp(C\Delta^2/b)$ under this law. This follows from

~~~math
 \ln(2^b\rho^k(1-\rho)^{b-k})
   = b\big(\rho\ln(2\rho)+(1-\rho)\ln(2(1-\rho))\big)
        +(k-b\rho)\ln(\rho/(1-\rho))
~~~

with $`|k-b\rho|\le\Delta/2`$ and Taylor's inequality on $[1/4,1/2]$. Counting and concatenating the good blocks gives (5).

For such an anchor set $`u_i=(2^{-i}A\bmod M)/M`$ and $`e_i=\lfloor q u_i\rfloor`$, using the modular inverse. Its binary expansion repeats the rotated bits of $A$. Thus $`k_i=\lfloor 2^b u_i\rfloor`$ has at most $b/2-\Delta$ ones. The state $`e_i`$ is either $`k_i`$ or $`k_i-1`$.

Let $`z_i(j)=2^{-i}j\bmod q`$, a cyclic rotation on $b$ bits. In adding $jM/q$ to $A$ the carry into site $i$ for the canonical output is

~~~math
            C_i(j)=\mathbf 1_{\{z_i(j)\ge q-e_i\}} .                \tag{6}
~~~

Indeed rotating by $i$ sites makes the incoming carry at $i$ the initial carry. The rotated addends divided by $M$ are $`u_i`$ and $`z_i(j)/q`$. Their sum is at least one exactly when the carry is one, including equality for the canonical zero output. Formula (6) also works at label zero since $`A<M`$ by (5)'s window restriction.

Hence as a function of the bits of $`z_i(j)`$ this vector is a weak or strict upper threshold at $`q-k_i`$. The threshold word has at least $b/2+\Delta$ ones, as it is the bitwise complement of $`k_i`$. Consider the vector space of functions of the label over $`\mathbb F_p`$. All of (6), simultaneously over sites and the chosen anchors, lie in a space of dimension

~~~math
                           O(q e^{-t}).                              \tag{7}
~~~

To verify this, express the threshold as the disjoint union of cylinders specified by the first differing bit, with an extra equality cylinder in the weak case. Each cylinder is the set of labels with a prescribed prefix after rotation. Put $h=\lfloor\Delta/2\rfloor$. The span of all prefix cylinders of length at most $b-h$ has dimension at most $b2^{b-h}$ across all rotations, using length exactly $b-h$ in each order. This is $O(qe^{-t})$ since $h\ln2\ge t+\ln b$ for large $b$ when $t/b$ is small enough. For a longer prefix, the specified bits include at least $b/2+\Delta-h$ ones. Indeed the first difference has a one in place of a zero, or there is equality. Expand its indicator as a product of bit variables and of one minus bit variables. Every resulting monomial has degree at least $b/2+\Delta/2$ irrespective of rotation. Their total number is at most $2^b\exp(-\Delta^2/(2b))$ by the binomial tail bound, proving (7).

At each site the output vector of bits is the fixed vector of addend bits plus the anchor bit times the vector of ones, plus $`C_i-2C_{i+1}`$ where $`C_L=C_0`$. Multiplying by $x^i$ and summing places the vectors $`\Phi_b(A)`$ in one affine space of dimension $O(qe^{-t})+1=O(qe^{-t})$, since $t/b$ is small. Some set of that many label coordinates is injective on this space by linear elimination. Each coordinate has at most $e^S$ choices. Thus the anchors of (5) give at most $\exp(O(qe^{-t}S))$ different vectors. As $qe^{-t}S\le L/b$, the largest fiber gives the claimed upper estimate.

## A coefficient of one for many translations

The upper estimate in (2) has the following refinement along every sequence with $\gamma\to\infty$,

~~~math
                 R_b\le(1+o(1))\frac{L\ln\gamma}{b}.                \tag{8}
~~~

Put $v=\ln\gamma$. Then $b\to\infty$, and $v\le b\ln2+O(\ln b)$ by $S\le L\ln2$. Pass to a subsequence where $v/b$ converges. Limit $\ln2$ is immediate from $`R_b\le L\ln2`$.

In the two remaining cases write

~~~math
     K(\rho)=\rho\ln(2\rho)+(1-\rho)\ln(2(1-\rho)).
~~~

Bias each block as above at density $\rho$ bounded away from zero and at most $1/2$. Require all prefix deviations at most $u$ with $u/\sqrt b\to\infty$. The stopped-sum argument gives probability at least $1/2$ per block. Every cyclic window then has at most $b\rho+3u$ ones. The displayed formula for the log probability of a block gives at least

~~~math
    2^L\exp\left[-\frac Lb\left(
           bK(\rho)+u|\ln(\rho/(1-\rho))|+\ln2\right)\right]
~~~

anchors. It suffices that the parenthesis be $(1+o(1))v$ and that the dimension in (7) be $O(qe^{-v})$, since $qe^{-v}S=L/b$.

If $v/b\to0$, use

~~~math
     h=\left\lceil\frac{v+\ln b}{\ln2}\right\rceil,\qquad
     u=\sqrt b\,v^{1/4},\qquad
     b(1/2-\rho)=3u+h+\sqrt{bv/2}.
~~~

Here $u+h=o(\sqrt{bv})$. Taylor expansion gives $bK(\rho)\sim v$ and the other terms in the parenthesis are $o(v)$. The short prefix cylinders have dimension at most $b2^{b-h}$. Longer ones now have monomials of degree at least $b/2+\sqrt{bv/2}$, giving the required dimension by the same binomial bound.

If the limit lies strictly between zero and $\ln2$, take $u=b^{2/3}$ and choose $`0<\rho<1/2`$ with $K(\rho)=v/b+b^{-1/8}$. These densities stay away from both endpoints, and the parenthesis is again asymptotic to $v$. Count the possible thresholds directly. There are at most

~~~math
   2b\sum_{k\le b\rho+3u}\binom bk
        \le 2b\,2^b\exp\big(-bK(\rho+3u/b)\big)
        \ll q e^{-v}
~~~

vectors in (6), allowing the $b$ rotations and both strict and weak tests. The binomial bound follows by summing the probabilities at density $\rho+3u/b$, where each string in the lower tail has probability at least that at the threshold weight. The final inequality uses $bK(\rho+3u/b)=v+b^{7/8}+O(b^{2/3})$. This proves (8) in all cases.

## The first passing integer

For the reductions in (3), the lower bound on the first passing $b$ follows from $`R_b/(qa)\to1`$ uniformly when $b2^b H$ is small enough. At the first $b$ with $b2^b H$ larger than a sufficiently large absolute constant we still have $L\sim n$, $a\sim S\sim LH$ by the one-coordinate argument. Then $\gamma$ is large enough for (2) to imply (1). This proves the stated order of the first passing integer.

For the equivalence, uniform growth means at least $`e^{c_0n}`$ distinct readings on the first $n$ powers for some absolute $`c_0>0`$ at every sufficiently large input. Removing fewer than $b$ sites costs at most $b\ln2$ from this log count. Thus a sufficiently large fixed $b$ makes $\gamma$ uniformly large and gives (1).

If growth fails, choose successively smaller positive $H$ and sufficiently large bit lengths as in the [prime quantifier argument](the-number-of-binary-checksums-with-a-large-fiber.md#prime-quantifiers). This produces reductions satisfying the hypotheses of (3), even in the smaller order range and prescribed density-one sets along the given bit lengths. Every fixed $b$ then fails (1) eventually on that sequence by (3). This proves the equivalence.
