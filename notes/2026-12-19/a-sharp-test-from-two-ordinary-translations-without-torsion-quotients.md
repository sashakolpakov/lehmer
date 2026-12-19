# A sharp test from two ordinary translations without torsion quotients

At a single prime we compare the masses in common under translation by one and by a prescribed integer $m$. We obtain a sharp lower bound with error $O(m^{-2})$. If uniform exponential growth fails, the bound is attained to this precision even after requiring that no quotient of two distinct conjugates of the recovered lift be a root of unity. Ordinary binary collisions on a short interval detect this restriction.

## The finite test

Let $p$ be an odd prime of bit length $n$, $N=n+1$, and $y$ a residue of order at least $n$. Use the [ordinary integer counts](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question). Thus $N_j(a)$ counts ordered pairs of subsets of $`\{0,\ldots,j-1\}`$ whose power sums differ by $a$ at $y$. Put

~~~math
 \begin{aligned}
    F_s(x)&=N_s(y^{-1}x)N_{n-s}(-y^{n-s}x),\qquad 0\le s\le n,
    \\ L(a)&=\sum_{s,x}\min(F_s(x),F_s(x+a)),
    \\ D&=1-L(1)/L(0),\qquad pb=\sum_a L(a)/L(0),
    \\ Q_m&=L(m)/L(0)+m^2D^2 .
 \end{aligned}
~~~

All shifts are additive in the prime field. We take $m$ to be a positive integer. Uniform exponential growth means that for some constant $c>0$, at all sufficiently large primes and all eligible multipliers the first $n$ powers starting with one have at least $e^{cn}$ distinct subset sums. Restrict to

~~~math
                      pb\le n^{\lceil\log_2 n\rceil}.                 \tag{1}
~~~

Use the following additional test when excluding torsion quotients. All logarithms rounded up in this test can be implemented by comparing integers.

1. Set $V=2+\lceil\log_2(pb)\rceil$ and $w=V\lceil\log_2(2V)\rceil^5$. Require $w\le n$. Take all nonzero signed differences of pairs of binary words of length $w$ agreeing at $y$. Use their coefficients in ascending order of powers. Require at least one such difference.
2. Remove initial powers of $X$ and take the monic polynomial gcd in $\mathbb F_p[X]$. For each $1\le a\le 2w^2$ repeatedly divide out the gcd with $X^a-1$ until that gcd equals one. Call the remaining polynomial $P$ and require $d=\deg P>0$.
3. In $\mathbb F_p[X]/(P)$ require the rank over $\mathbb F_p$ of
   $1,X^q,\ldots,X^{(d-1)q}$ to equal $d$ for every $2\le q\le 2d^4$.

Write $G(v)=2\Phi(-\sqrt v)$ with $\Phi$ the standard normal distribution function. Define

~~~math
      v_\star e^{v_\star}=\pi/8,\qquad v_\star>0,\qquad
      q_\star=G(v_\star)+2v_\star/\pi<1 .
~~~

**Theorem.** As $m\to\infty$, uniformly under (1) alone,

~~~math
                  \boxed{Q_m\ge q_\star-O(m^{-2}).}                        \tag{2}
~~~

If uniform exponential growth of ordinary subset sums fails, for **every sufficiently large** $m$ there are arbitrarily large primes and eligible multipliers satisfying (1) and all three steps above with

~~~math
                        Q_m=q_\star+O(m^{-2}).                            \tag{3}
~~~

Consequently it suffices for growth to prove that for arbitrarily large $m$ and all sufficiently large primes depending on $m$, every eligible multiplier passing (1) and the additional test has $Q_m\ge 1$. Uniform growth itself forces this by the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin), since then $D$ is bounded below absolutely. The improvement to one remains open.

## Recovering the lift from the collisions

Throughout this section suppose (1) and $D\to0$. Write $U=1+\ln(pb)$. The [lift without profile assumptions](a-tauberian-converse-at-one-abel-parameter.md#obtaining-the-lift-without-profile-assumptions) gives a reciprocal nontorsion algebraic unit $\alpha$ reducing to $y$. Its monic minimal polynomial $P_0$ has degree $d_0$, and with $H=\ln M(\alpha)$,

~~~math
  \begin{gathered}
       d_0\ll U\ll(\ln n)^2,\qquad
       (\ln n)^{-3}\ll H\sim\pi D^2/4,
       \\ R_j=N_j(0)/4^j,\qquad f=-N^{-1}\ln R_N
                  \le H+d_0\ln(10N)/N\le H+o(H^4).
  \end{gathered}                                                       \tag{4}
~~~

In particular $n\to\infty$. Also $d_0\to\infty$ since there are only finitely many units of bounded degree and bounded log measure by the coefficient bounds. Thus $U\to\infty$, and $w\asymp U\ln^5(3+U)=o((\ln n)^3)$. Any polynomial of degree at most $n$ and coefficient one-norm at most $10N$ vanishes at $y$ exactly when it vanishes at $\alpha$. Indeed a nonzero value at $\alpha$ has log absolute norm at most $nH+d_0\ln(10N)<\ln p$. Reduction to zero would force divisibility of this norm by $p$.

### The gcd over the rationals

Let $r=\lceil4U\rceil$. The [return-cost inequality (1)](the-return-cost-of-a-block-from-the-constant-character.md#a-finite-bound-at-every-length) gives

~~~math
             -\ln R_r\le rf+\ln(pb)+O(1+fU)\lt r\ln2
~~~

eventually. Thus a nonzero signed collision exists in width $r$ since identical word pairs alone have probability $2^{-r}$. Pad one such collision to width $w$. The monic rational gcd $A$ of all trimmed collisions at width $w$ therefore has degree $O(U)$. Each trimmed polynomial is normalized to have leading coefficient one and has constant coefficient $\pm1$. The same holds for $A$, which is integral by Gauss's lemma. We have $P_0\mid A$ by the norm test. Every equality at $y$ in this width gives equal remainders modulo $A$, and conversely since $P_0\mid A$.

We show that the entire noncyclotomic part of $A$ equals $P_0$, including multiplicities. Suppose $P_0 Q\mid A$ for some monic irreducible noncyclotomic $Q$, allowing $Q=P_0$. Take a root $\theta$ of $Q$ and put $H'=\ln M(\theta)$. Then $\theta$ is a nontorsion unit. The log support $S_w$ of the binary reading at $y$ obeys the [embedding box bound](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length)

~~~math
                     S_w\le wH+d_0\ln(10w)=o(w).
~~~

In fact the support at $\theta$ has at most this log size since every collision at $y$ gives a collision at $\theta$. By the [collision rate bound (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), its log support is at least $w I(H')$, where $I$ is increasing and strictly positive at every positive argument. Indeed the negative log collision probability at width $w$ is at least $w$ times the infimum rate, and at most the log support. It follows that $H'\to0$.

We can now use both factors at once, with no loss in the coefficient of $H$. Take the real monic polynomial with roots the reciprocals of the expanding roots of $P_0 Q$, keeping multiplicities. Take $T$ to be multiplication by $X$ on the real polynomial ring modulo this polynomial and let $v$ represent one. Then $v$ is cyclic, $T$ has spectral radius less than one and $|\det T|=e^{-H-H'}$. By the [dimension-independent inclusion (1)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) the compact set

~~~math
            \mathcal A=\left\{\sum_{i\ge0}\epsilon_i T^i v:
                                          \epsilon_i\in\{-1,1\}\right\}
~~~

has positive volume, since the determinant eventually exceeds $\sqrt{48/49}$. There are at most $e^{S_w}$ distinct sign prefixes of length $w$. To see this, reverse each binary word and change its bits to signs. For two words agreeing at $y$ with difference polynomial $B$, the sign prefixes differ by $2T^{w-1} B(T^{-1})v=0$ since $P_0 Q\mid B$. This works for repeated roots as well. The cover of $\mathcal A$ by translates of $T^w\mathcal A$ gives

~~~math
              w(H+H')\le S_w\le wH+d_0\ln(10w).
~~~

But $\deg Q\ll U$, so the [degree lower bound on log measure](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length) gives $H'\gg(\ln(3+U))^{-3}$, with bounded degrees covered by finiteness. This contradicts $H'\le d_0\ln(10w)/w\ll(\ln(3+U))^{-4}$.

### Reduction and the ranks of the powers

The field gcd in step 2 is exactly $A\bmod p$. Compute the rational gcd one polynomial at a time. At each step divide both inputs by their monic gcd. The resulting coprime monic integral polynomials have degree at most $w$ and all roots of modulus at most two, by leading-term dominance for the original signed polynomials. Their nonzero resultant has absolute value at most $4^{w^2}<p$ for large $n$. Thus they remain coprime modulo $p$.

Every cyclotomic factor has order $a\le2w^2$ by $\varphi(a)^2\ge a/2$, which follows prime by prime in Euler's product. The remaining $P_0$ stays coprime to $X^a-1$ modulo $p$ throughout this range, since the nonzero norm of $\alpha^a-1$ has log absolute value at most $d_0\ln2+aH=o(n)$. Hence $P=P_0\bmod p$ and $d=d_0$.

In fact for every $1\le q\le n/(\ln n)^2$, let $r_q$ be the rank in step 3. We have simultaneously

~~~math
      \boxed{r_q=[\mathbb Q(\alpha^q):\mathbb Q],\qquad
         H_q:=\ln M(\alpha^q)=\frac{q r_q}{d}H .}                     \tag{5}
~~~

For distinct conjugates $\lambda,\mu$ with $\lambda^q\ne\mu^q$, take the norm of the difference of the powers in $\mathbb Q(\lambda,\mu)$. Its log absolute value is at most

~~~math
                      d^2\ln2+2qdH=o(n).
~~~

Indeed each embedding of $\mathbb Q(\lambda)$ or $\mathbb Q(\mu)$ extends to the joint field in at most $d$ ways. Thus at any common reduction of the roots above $p$, no distinct $q$-th powers coalesce. At $q=1$ this gives separability modulo $p$. Over a splitting field the rank is now the number of distinct $q$-th powers by the Vandermonde matrix. This is the degree stated in (5), and counting embeddings gives the log measure formula.

A root of unity of order $a$ in $\mathbb Q(\lambda,\mu)$ has $\varphi(a)\le d^2$, hence $a\le2d^4\le n/(\ln n)^2$ eventually. This proves that step 3 is equivalent, along the sequences under consideration, to the absence of torsion quotients between distinct conjugates. In particular no polynomial of the form $B(X^j)$ with $j>1$ can occur as $P_0$ after this test.

### A check with larger coefficients

One can also recover $P_0$ directly. Put $l=\lceil\log_2 n\rceil^3$ and take the monic integer polynomial of smallest degree at most $l$ vanishing at $y$ modulo $p$, with every coefficient bounded in absolute value by $2^l$. Along the same sequences the answer exists and is unique. The coefficient one-norm of $P_0$ is at most $2^d e^H\le 2^l$. For every candidate the log absolute norm of a nonzero value at $\alpha$ is bounded by

~~~math
                     lH+d\ln((l+1)2^l)=o(n).
~~~

Thus $P_0$ divides every candidate, proving the assertion.

## The mass in common under integer translations

Continue under (1) with $D\to0$. We prove

~~~math
 \boxed{\begin{aligned}
     D&=2\sqrt{H/\pi}+O(H^{3/2}),
     \\ E_j&=\frac{L(j)}{L(0)}-G\left(\frac\pi2 j^2D^2\right),
     \\ \max_{1\le j\le n}|E_j|+\sqrt H\sum_{j=1}^n|E_j|&\ll H .
 \end{aligned}}                                                       \tag{6}
~~~

No rank restriction is used here. Work on $\mathbb Z[\alpha]$. Condition independent signed digits, with probabilities $1/4,1/2,1/4$ at $-1,0,1$, on a return of length $N$. Read them by $x\mapsto\alpha x+\xi$ starting at zero. Choose a uniform position before conditioning its digit to be zero. Let $\nu$ be the joint law of the position and the state immediately after this digit, under the two conditions. For $1\le j\le n$ we have

~~~math
         \frac{L(j)}{L(0)}
              =\sum_{s,x}\min(\nu(s,x),\nu(s,x+j)).
~~~

Indeed the omitted position $s+1$ leaves the first $s$ digits multiplied by $\alpha$ and requires the last $n-s$ digits to read $-\alpha^{n-s}x$. This gives exactly the weights $F_s(x)$ after reduction, up to common normalization. The norm test after (4) identifies the states and their comparisons since the coefficient one-norm of a difference of two partial readings minus the shift is at most $3N$.

Set $\phi=\sqrt\nu$, $\kappa=1-e^{-2H}$, and write $T\phi(s,x)=\phi(s,x+1)$ in this section. We use the [one-step expansion (4)–(5)](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#from-an-omitted-digit-to-a-linear-difference-equation) and the [total variation estimate (8)](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#total-variation-at-the-same-precision). Their hypotheses on the order hold by (4). In particular the latter estimate and $1-\langle\phi,T\phi\rangle=H+O(H^2)$ give the first line of (6). There are real functions $a,Y$ with

~~~math
 \begin{gathered}
    |a|\le2,\qquad \mathbb E_\nu |a|^6\ll H^3,\qquad
    \|a-Y\|_{L^2(\nu)}\ll H^{3/2},\qquad Y(x+1)=Y(x)-2\kappa,
    \\ T^{\pm1}\phi=\phi(1\pm a+a^2/2-2H)+O_{\ell^2}(H^{3/2}).
 \end{gathered}                                                       \tag{7}
~~~

Here $a$ is a difference of conditional digit means. We also use $\mathbb E_\nu |Y/\sqrt\kappa|^6\ll1$ from the [exponential moment bound on the two rows defining the bias variable](the-signed-cubic-defect-and-the-whole-translation-profile.md#the-part-of-the-bias-visible-in-the-translation).

### Following the recursion away from the center

Split by position and coset of $\mathbb Z$ in the order. Each such line has coordinate $z=Y/\sqrt\kappa$ on a grid of spacing $\Delta=2\sqrt\kappa$. On each occupied line take the point nearest zero in this coordinate, breaking a tie arbitrarily, and orient the two rays outward from that point. The function $g(z)=e^{-z^2/4}$ has outward ratio

~~~math
          g(z\mp\Delta)/g(z)=e^{\pm Y-\kappa}\le1
~~~

for an edge corresponding to $x\mapsto x\pm1$. The exponential is Lipschitz for exponents at most two. Replacing $Y$ by $a$ there and expanding gives error at most $C(|Y-a|+|a|^3+H|a|+H^2)$ from the coefficient in (7). Therefore the residuals $r_i$ in

~~~math
          \phi_i=(g_i/g_{i-1})\phi_{i-1}+r_i\qquad(i\ge1)
~~~

have combined second norm $O(H^{3/2})$ over both rays and all lines. The subscript denotes distance in grid steps from the center. The two orientations at the center use the two estimates of (7).

On each line first approximate $\phi$ by $\psi^0=(\phi_0/g_0)g$. Along a ray,

~~~math
      \phi_j-\psi^0_j=\sum_{i=1}^j(g_j/g_i)r_i,\qquad
          g_j/g_i\le e^{-\kappa(j-i)j}\le e^{-\kappa(j-i)^2}.
~~~

Indeed the initial coordinate is within $\Delta/2$ of zero and $i\ge1$. The final convolution kernel has sum $O(H^{-1/2})$, giving $`\|\phi-\psi^0\|_2\ll H`$. Replace $\psi^0$ by $\psi$ proportional to $g$ on each line and with the same second norm there as $\phi$. This at most doubles the error by the reverse triangle inequality.

We record also the estimate needed to sum over translations. Write $`\|u\|_{2,1}`$ for the second norm over lines of the sums of absolute values on each line. Then

~~~math
     \|\phi-\psi\|_2\ll H,\qquad
     \|\phi-\psi\|_{2,1}\ll H^{3/4},\qquad
     \|\phi\|_{2,1}+\|\psi\|_{2,1}\ll H^{-1/4}.                      \tag{8}
~~~

For $j>i$ the column sum of $g_j/g_i$ is $O(\min(H^{-1/2},(Hi)^{-1}))$ by the two bounds above. These column sums have second norm $O(H^{-3/4})$ by splitting at $H^{-1/2}$. Thus Cauchy–Schwarz against the residuals gives the required $O(H^{3/4})$ for this part. For $j=i$ we have $`\|z^3r\|_2\ll1`$ by the sixth moment of $z$ under $\nu$, since each residual is bounded by the sum of the two adjacent values of $\phi$. Interpolation gives $`\|zr\|_2\le\|r\|_2^{2/3}\|z^3r\|_2^{1/3}\ll H`$. The sum of $(1+z^2)^{-1}$ on a line is $O(H^{-1/2})$, so $`\|r\|_{2,1}\ll H^{3/4}`$ by Cauchy–Schwarz. This proves the middle bound for $\psi^0$. On every line $`\|g\|_1/\|g\|_2\ll H^{-1/4}`$ by comparison with Gaussian integrals. This handles the normalization change and proves the last estimate too.

### From the lines to ordinary counts

For any nonnegative $u,v,w$,

~~~math
         |\min(u^2,w^2)-\min(v^2,w^2)|\le 2w|u-v|.
~~~

Apply this successively to the two arguments of the translated minimum. With $r'=|\phi-\psi|$ the resulting error is at most $2\langle r',T^j\phi\rangle+2\langle\psi,T^j r'\rangle$. It is $O(H)$ at every shift by (8). Its sum over all integer shifts is $O(\sqrt H)$ by the other two estimates of (8), since summing a correlation over all shifts multiplies the two sums on each line.

For the normalized Gaussian on a line put $u=j\Delta\ge0$ and $h(z)=g(z)^2=e^{-z^2/2}$. The continuous overlap, divided by $\int h$, is

~~~math
       \frac{\int\min(h(z),h(z-u))\,dz}{\int h(z)\,dz}
                   =2\Phi(-u/2)=G(j^2\kappa).
~~~

The normalized grid overlap differs by $O(\Delta^2(1+u)e^{-u^2/8})$, uniformly in the grid offset. Indeed the numerator uses the two outer Gaussian tails meeting at $u/2$. The total variation of its derivative, including the jump there, is $O((1+u)e^{-u^2/8})$ by integration of the absolute second derivative on the two tails. Midpoint quadrature with spacing $\Delta$ costs at most a constant times $\Delta^2$ times this variation, by subtracting a linear function on each grid cell. The denominator has error $O(\Delta^2)$ and the continuous ratio is $O(e^{-u^2/8})$. This proves the claimed error, which sums to $O(\Delta)$ over $j\ge1$. Average with the unchanged line masses.

Finally $\kappa=\pi D^2/2+O(H^2)$ by the first line of (6). The error in replacing $G(j^2\kappa)$ by $G(\pi j^2D^2/2)$ is $O(jH^{3/2}e^{-cHj^2})$ by the derivative in the square root argument. This is $O(H)$ uniformly and $O(\sqrt H)$ in sum, proving (6).

## The sharp bound and its attainment

For (2) we can restrict to $Q_m<1$. Thus $D\le1/m$ and $D\to0$. By (4), $H\ll m^{-2}$ and $m=O((\ln n)^{3/2})=o(n)$, so (6) applies. Put $v=\pi m^2D^2/2$. Then

~~~math
                 Q_m=G(v)+2v/\pi+O(m^{-2}).
~~~

The function on the right without the error is strictly convex and its derivative for $v>0$ is $2/\pi-e^{-v/2}/\sqrt{2\pi v}$. Its minimum is $q_\star$, proving (2). The derivative is negative near zero, so $q_\star<1$. The constants are uniform because the estimates apply with absolute constants on every sequence with $Q_m<1$.

Suppose uniform growth fails. By the [all-prime implication](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) there are nontorsion units of arbitrarily small positive log measure. Use the [class product and power selection](a-square-root-test-for-matches-at-every-large-block-length.md#choosing-a-prescribed-scale-and-many-copies). In detail, group the conjugates of a nontorsion unit of log measure below $m^{-4}$ by having a root of unity as quotient. All classes have equal size by Galois transitivity. The products within classes are a single conjugacy orbit and no two have torsion quotient, since each product is a common power of any representative times a root of unity. Their total log measure equals the original one. Positive powers preserve the degree and multiply log measure by their exponent. We can therefore choose a unit $\alpha$ with no such quotients and

~~~math
                        H=\frac{v_\star}{2m^2}+O(m^{-4}).
~~~

This unit is [reciprocal](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) for large $m$.

For each fixed large $m$ choose arbitrarily large primes admitting reduction of $\alpha$ to $y$. Such primes are unbounded, since at a large multiple of any finite list of primes the minimal polynomial has absolute value greater than one and is congruent to its unit constant coefficient at each listed prime. With $d=\deg\alpha$ fixed at this stage, take $n$ large enough that

~~~math
                 nH+d\ln(10N)<\ln p,\qquad d\ln(10N)/N\le H^4 .
~~~

The norm test transfers every comparison in (6) and ensures order at least $n$ by testing $X^j-1$ for $1\le j<n$. The box count gives $f\le H+H^4$, so (7) and the one-step estimate give $D=2\sqrt{H/\pi}+O(H^{3/2})$ and the proof of (6) applies directly to this lift.

We can also impose (1). On a return, the state at a given phase has absolute value at most $N$ at every embedding, using the preceding digits at roots of modulus at most one and solving backwards from zero at expanding roots. Partitioning real coordinates and the real and imaginary parts of complex coordinates into intervals of length $1/3$ gives at most $(10N)^d$ possible states, since a nonzero difference has absolute norm at least one. For a probability law $\mu$ supported on $r$ states, $\sum_{x,x'}\min(\mu(x),\mu(x'))\le r$. Thus the [omitted state formula](recovering-the-subset-count-from-the-constant-character.md#a-direct-finite-comparison) gives $pb\le(10N)^d$, within (1) for sufficiently large $n$ at fixed $m$.

The collision test recovers this particular polynomial. In the proof of (4) the extracted polynomial has degree $O((\ln n)^2)$ and log measure $O(D^2)$. If distinct from the chosen minimal polynomial, their nonzero resultant is divisible by $p$. Its log absolute value is at most the product of the two degrees times $\ln 2$ plus each degree times the other log measure, by the product over pairs of conjugates. This is $o(n)$ on choosing $n$ also large enough that $d\le\ln n$. Hence the two polynomials coincide. The extraction and rank arguments apply along any sequence $m\to\infty$ with these choices of primes, so all three steps hold for arbitrarily large primes at every sufficiently large $m$. Now $v=v_\star+O(m^{-2})$ and (6) proves (3).

## Which powers can have small loss

Return to the assumptions (1) and $D\to0$, allowing rank drops. For any $1\le q\le n/(\ln n)^2$ set $x=y^q$, and use $D_x,b_x$ for the counts at $x$ at the same bit length. We make no extra order assumption at $x$. Suppose also $pb_x\le n^{\lceil\log_2 n\rceil}$. With $r_q$ as in (5), we have

~~~math
   \boxed{\begin{aligned}
          D_x\to0 &\quad\Longleftrightarrow\quad
                              (q r_q/d)D^2\to0,
          \\ \frac{D_x^2}{D^2}&=\frac{q r_q}{d}(1+O(H_q))
                                   \qquad\text{if } D_x\to0 .
   \end{aligned}}                                                       \tag{9}
~~~

To see necessity, the [single-digit estimate](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality) gives $f_x\ll D_x$, since squared Hellinger loss divided by two is bounded by total variation and the zero-digit weights are at least $1/(2N)$. Apply the [return-cost bound](the-return-cost-of-a-block-from-the-constant-character.md#a-finite-bound-at-every-length) to $x$ with $t=\lceil C(\ln n)^2\rceil$ for any large fixed $C$. Its negative log return probability divided by $t$ is at most $o(1)+O(1/C)$. This return lifts to $\alpha^q$ even before knowing that $H_q$ is small. Indeed

~~~math
               tH_q+r_q\ln(2t)\le tqH+d\ln(2t)=o(n)
~~~

by (4) and the range of $q$. Thus the [native collision rate bound (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives $I(H_q)\le o(1)+O(1/C)$. Taking $C$ arbitrarily large gives $H_q\to0$.

Conversely, if $H_q\to0$ then $H_q\ge H$ since $[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\le q$. Thus $r_q\ln(10N)/N=o(H_q^4)$ and the full norm test and box bound apply to the reciprocal unit $\alpha^q$. The one-step estimate gives $D_x^2=4H_q/\pi+O(H_q^2)$. This direction needs no cap at $x$. Combining with (5) and (6) proves (9).

In particular, when step 3 holds, all the ranks in (9) equal $d$. If both losses tend to zero, the squared loss at the power is then asymptotic to $q$ times the original one. This rules out equal small losses even at a single squaring for these multipliers. It does not rule out small loss at the original multiplier.
