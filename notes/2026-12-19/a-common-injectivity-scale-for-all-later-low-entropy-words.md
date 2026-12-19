# A common injectivity scale for all later low-entropy words

At an entropy decrease the [short progression obstruction](almost-all-subset-sums-on-every-short-progression-at-the-same-multiplier.md) can hold at **every subsequent minimizing multiplier at once**. There is no bound on the number of changes of minimizing polynomial. The same conclusion holds at every sufficiently close competitor, including at other primes.

The useful point is that the scale is measured at the **earlier** width. We can test the existence of a large fiber at a later multiplier, with no prescribed upper bound on how far ahead to look. The proof does not require a controlled successor to the entropy decrease.

## Statement in prime cycles

Write $n_j=2^j$. At index $j$ use all primes $p$ of bit length $4n_j^2$ and all $x\in\mathbb F_p^\times$ of order at least $4n_j^2$. Let $b(p,x,j)$ be the entropy in nats of the fair binary sum on the first $2n_j$ powers, divided by $2n_j$. Set

~~~math
     b_j=\min_{p,x} b(p,x,j),\qquad
     \Delta_j=b_{j-1}-b_j,\qquad
     V_j=\frac{2^j(\ln j)^2}{j^4}.
~~~

**Theorem.** Suppose uniform exponential growth fails. Then for infinitely many $j$ we have

~~~math
          \Delta_j\gg b_j^{3/4}\frac{(\ln j)^{3/4}}{j^{7/4}}
                          \gg \frac{(\ln j)^3}{j^4}.                  \tag{1}
~~~

Fix any $C>0$. At every sufficiently large such $j$ the following holds simultaneously for all $t\ge j$ and all eligible pairs at index $t$ with

~~~math
                       b(p,x,t)\le b_j+\Delta_j/2 .                  \tag{2}
~~~

For positive integers $w,q$ with $w\sqrt q\le C V_j$, let $\Lambda$ be the lattice of integer relations on $1,x^q,\ldots,x^{q(w-1)}$ in the prime cycle. There are constants $c_C,\delta_C>0$ such that

~~~math
 \boxed{\displaystyle
       \big(\det(BB^{\mathsf T})\big)^{1/(2r)}\ge j^{c_C}}              \tag{3}
~~~

for every matrix $B$ of $r\ge1$ independent rows in $\Lambda$. In particular on any $s\ge1$ of the $w$ positions, with ordinary digits from $0$ through $M-1$ for any $2\le M\le j^{\delta_C}$, each reading occurs at most

~~~math
                            \exp(s j^{-\delta_C})                     \tag{4}
~~~

times. Starting the progression elsewhere makes no difference.

There is also exact binary injectivity whenever $`w\sqrt q\le c\,2^j\Delta_j/j`$ for a sufficiently small absolute $c$. At the indices of (1) this includes $w\sqrt q\le c'2^j(\ln j)^3/j^5$.

Every later minimizing pair satisfies (2) by monotonicity. Thus the following would suffice for uniform growth. At each sufficiently large $j$, find **one** $t\ge j$ and **one** minimizing pair at $t$ with a progression $w\sqrt q\le C V_j$ on which some $s$ binary sites have a fiber of log size at least $s/\ln j$. The choice of $t$ can depend on $j$. One may use (2) in place of minimization. With the smaller exact injectivity threshold, a single collision would suffice.

## Comparing a unit at an earlier width to its limiting rate

For a nontorsion algebraic unit $\alpha$ write $h_N(\alpha)$ for the Shannon entropy of the fair binary reading on its first $N$ powers and $\ell(\alpha)=\lim_N h_N(\alpha)/N$. Entropy per position is nonincreasing by decreasing increments. Let $d$ be the degree and $H=\ln M(\alpha)$. For every $N\ge1$,

~~~math
 \begin{aligned}
       0\le h_N(\alpha)/N-\ell(\alpha)&\ll d\ln(2N)/N,
                   \\ h_N(\alpha)/N&\le H+O(d\ln(2N)/N).
 \end{aligned}                                                        \tag{5}
~~~

For the first inequality, center a length-$`2N`$ word at the cut with exponents $[-N,N)$ by multiplying by a unit. Given the total, the difference of two possible left readings equals the opposite difference of the right readings. At any conjugate of modulus at least one use the negative exponents to bound its magnitude by $N$. At the other conjugates use the nonnegative exponents to obtain the same bound. Some conjugate of every nonzero difference has magnitude at least one by the algebraic norm. Thus there are at most $(C_1 N)^d$ possible left readings given any total. Indeed use real coordinates at real embeddings and real and imaginary parts at one of each complex pair, then partition a containing box into cubes of side $1/2$. This gives

~~~math
                 2h_N(\alpha)-h_{2N}(\alpha)\le d\ln(C_1 N).
~~~

Divide by $2N$ and sum at successive doublings to prove the first estimate. For the second, divide each embedding coordinate of the original reading by $\max(1,|\beta|)^{N-1}$ at conjugate $\beta$. All scaled values have modulus at most $N$, and some scaled conjugate of every nonzero difference has magnitude at least $\exp(-(N-1)H/d)$ by the same norm. The grid count proves the second estimate.

We will also use

~~~math
                 \ell(\alpha)\ge (1-e^{-2H})/2.                       \tag{6}
~~~

Indeed at widths through the degree the entropy increments are $\ln 2$. Later, the linear regression on the reading explains at least $1-e^{-2H}$ of the variance of the last fair sign by the [Gram ratio argument](almost-all-subset-sums-on-every-short-progression-at-the-same-multiplier.md#how-close-the-unit-is-to-a-measure-minimum). The information about that sign is at least half its explained variance, proving (6).

## All powers of every unit below the same rate

The [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives $b_j\downarrow0$ under failure, $b_j\gg(\ln j/j)^3$, and

~~~math
                         b_{j-1}=\min_\gamma h_{n_j}(\gamma)/n_j
~~~

over nontorsion algebraic units, eventually. It also gives $b_{j-1}\le2b_j$ by monotonicity of the minimum total entropy. If the first inequality of (1) with small constant $\kappa>0$ failed for all sufficiently large $j$, then

~~~math
      b_{J-1}^{1/4}=\sum_{j\ge J}(b_{j-1}^{1/4}-b_j^{1/4})
            \le\frac\kappa4\sum_{j\ge J}\frac{(\ln j)^{3/4}}{j^{7/4}}
            \ll\kappa(\ln J/J)^{3/4}.
~~~

Choosing $\kappa$ sufficiently small contradicts the lower bound. This proves the selection.

Fix one selected index and put $n=2^j$, $a=b_j$, $L=\ln j$ and $\Delta=\Delta_j$. Consider **any** nontorsion algebraic unit $\alpha$ with $\ell(\alpha)\le a+\Delta/2$. By (6),

~~~math
                 H\le a+\Delta/2+O(a^2),\qquad H\le 2a                \tag{7}
~~~

for large $j$. For all positive integers $q$ put $d_q=\deg(\alpha^q)$, $H_q=\ln M(\alpha^q)\le qH$. We claim

~~~math
 \boxed{\begin{aligned}
                 d_q\sqrt q&\gg n\Delta/j &&\text{always},
                         \\ d_q&\gg n\Delta/j &&\text{if }a\le j^{-3/2}.
 \end{aligned}}                                                       \tag{8}
~~~

For the second bound take $\beta$ equal to the norm of $\alpha$ down to the field of $\alpha^q$. If $e$ is the extension degree, then $\beta$ is $\alpha^e$ times a root of unity, since all conjugates over this field have the same $q$-th power. It is a nontorsion unit with degree at most $d_q$ and log measure at most $H$. Indeed the sum of the positive parts of the logs over the embeddings of the power field is at most the corresponding sum over all embeddings of the original field, and repeated conjugates of $\beta$ can only increase that sum. Comparison at **length $n$** by (5) and (7) yields

~~~math
           a+\Delta=b_{j-1}\le h_n(\beta)/n
                          \le a+\Delta/2+O(a^2+d_q j/n).
~~~

Now $a^2/\Delta\ll a^{5/4}j^{7/4}/L^{3/4}=o(1)$ when $a\le j^{-3/2}$ by (1). This proves the second bound.

For the first bound remove the maximal substitution from the minimal polynomial of $\alpha$. Write it as $R(X^m)$ with the gcd of the positive exponents in $R$ equal to one, and put $\gamma=\alpha^m$. Then $R$ is irreducible and $H(\gamma)=H$, where $H(\cdot)$ denotes the log measure. Also

~~~math
                        \ell(\gamma)=\ell(\alpha).
~~~

Indeed $1,\alpha,\ldots,\alpha^{m-1}$ are independent over $\mathbb Q(\gamma)$ by degrees. At lengths divisible by $m$, the independent readings at $\gamma$ from the residue classes modulo $m$ therefore add their entropies exactly. The first estimate in (5) now gives

~~~math
                 a+\Delta\le h_n(\gamma)/n
                            \le a+\Delta/2+O((\deg\gamma)j/n),
                 \qquad \deg\gamma\gg n\Delta/j .
~~~

Apply the [exact stride factorization (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) to $\gamma$. Write $e'=[\mathbb Q(\gamma):\mathbb Q(\gamma^q)]$. There are positive integers $u,v,f$ and a nontorsion unit $\beta\in\mathbb Q(\gamma^q)$ with

~~~math
       q=vu,\quad u\mid e',\quad u\mid 2\varphi(\mathop{\mathrm{rad}}(v)),
       \qquad H(\beta)=\frac{u}{e'f}H.
~~~

If $e'f/u=1$ then $e'=u$ and $(e')^2\le2q$. Since $\mathbb Q(\gamma^q)\subseteq\mathbb Q(\alpha^q)$ this proves the first bound in (8). Otherwise $e'f/u$ is an integer at least two. The degree of $\beta$ is at most $d_q$. Again at length $n$,

~~~math
                a+\Delta\le h_n(\beta)/n
                  \le H/2+O(d_q j/n)
                  \le 3a/4+O(a^2+d_q j/n).
~~~

Thus $d_q\gg na/j$, also enough for (8). In particular this part of the proof needs no closeness of $H$ to a measure minimum at its own degree.

## The progression lattice at the common scale

By (1) and (8) put

~~~math
        R_*=\frac{n a^{3/4} L^{3/4}}{j^{11/4}},
             \qquad d_q\sqrt q\gg R_* .
~~~

If $a>j^{-3/2}$ then $`R_*/V_j\ge j^{1/8}/L^{5/4}\to\infty`$. Hence $w\sqrt q\le C V_j$ implies $w\le d_q$ and there are no native relations. In the other case assume $w>d_q$, and set $T=w/d_q$. By the stronger bound in (8),

~~~math
       H_q T^2 j\ll_C a V_j^2 j/R_*^2
                    =\frac{L^{5/2}}{j^{3/2}\sqrt a}\ll L .
~~~

In particular $H_q\ll_C L/j$, $\ln(1/H_q)\gg L$, and $\ln d_q\le\ln w\ll j$. The [angular estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives minimum log covolume per rank at least $c_C L$ for the native relations at $\alpha^q$. Indeed the angular parameter there is bounded by a constant times $\tfrac12\ln d_q+H_q$ by integrality of the discriminant. This proves (3) over the unit. The exact injectivity assertion follows directly from the first part of (8) at the stated smaller scale.

## Returning to the later prime

Take any pair in (2) and write $N=2^t\ge n$. The low entropy implies a nonzero signed binary relation on the $2N$ sites. As in the [partition lift](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence), trimming the ends gives a monic relation up to sign with unit constant term. Choose an irreducible factor vanishing at $x$. It gives a nontorsion unit $\alpha$ of degree $d\le2N$ with the same labeled binary partition. The argument applies to every such pair. The order excludes torsion since $\varphi(r)\ge r/(1+\log_2 r)$ for any possible order $r\ge4N^2$, and a nonzero norm of a word difference has log magnitude $O(N\ln N)$ since the factor has measure at most $\sqrt{2N}$. Thus

~~~math
                    \ell(\alpha)\le h_{2N}(\alpha)/(2N)
                               = b(p,x,t)\le a+\Delta/2 .
~~~

To lift a whole matrix as in (3), suppose its volume is at most $j^r$, and left multiply by the adjugate of an invertible $r$-column minor. Every resulting entry is a signed minor or zero and hence has modulus at most $j^r$. For any transformed row $z$, with $Z(X)=\sum_{i=0}^{w-1}z_i X^{qi}$, a nonzero value would have

~~~math
       \ln |N_{\mathbb Q(\alpha)/\mathbb Q}Z(\alpha)|
                       \le d(\ln w+r\ln j)+q(w-1)H=o(N^2).
~~~

Indeed $r\le w\le C V_j$ and $qw\le C^2 V_j^2$ uniformly in $t\ge j$. This is less than $\ln p$ and contradicts divisibility by $p$. Therefore every transformed row vanishes at the unit and so do the original rows, giving (3) by the native estimate with $c_C\le1$. For exact injectivity a signed difference at $w\sqrt q\le c n\Delta/j$ lifts by the same norm estimate using height one, $w\le n$ and $qw\le n^2/j^2$ for $c\le1$. The [stable Gaussian fiber count](almost-all-subset-sums-on-every-short-progression-at-the-same-multiplier.md#counting-a-fiber-on-a-mask) now gives (4) directly from (3) by padding.

## Exact injectivity after removing a small fraction

There is a stronger, simultaneous consequence for the same progressions. On every mask of size $s$ one may discard at most

~~~math
                            O_C(s\,j^{-c_C}\ln j)                      \tag{9}
~~~

positions and obtain **all digit sums distinct** on the remaining positions, for every alphabet from two through $\lfloor j^{c_C/2}\rfloor$. The retained set can be chosen once for all those alphabets.

In fact let $Q=j^{c_C}$, $m=\lfloor\sqrt Q\rfloor$, and $R=Q/(m-1)$. Work at large enough $j$ that $m\ge2$. Restrict the relation lattice to the mask and denote it by $L$. Every rank-$`a`$ sublattice has covolume at least $Q^a$ by (3) and zero padding.

Here is the [disjoint support argument](all-positive-renyi-orders-up-to-the-size-of-a-dissociated-set.md#projected-codimension-at-high-thresholds) with larger digits. Let $d$ be the largest number of sites with distinct $m$-ary sums. Randomly retain each of the $s$ sites with probability $p_0=e^{-\eta}$, giving $S$. Repeatedly delete the support of a nonzero relation with all coefficients of absolute value less than $m$ from the remaining sites until none exists. At most $d$ sites remain. Adding the removed relations gives a vector $v\in L$ supported on $S$ with the same coefficient bound, whose support size is at least $|S|-d$. This includes $v=0$ if nothing is removed.

By Jensen, summing over possible relations and using $`\|v\|^2\le(m-1)^2|\mathop{\mathrm{supp}}v|`$,

~~~math
 \begin{aligned}
  \exp\big(\tfrac\eta2(p_0s-d)\big)
     &\le \mathbb E\exp\big(\tfrac\eta2(|S|-d)\big)
     \\ &\le\sum_{v\in L,\ \|v\|_\infty\lt m}
                           e^{-\eta|\mathop{\mathrm{supp}}v|/2}
     \\ &\le\sum_{v\in L}e^{-\eta\|v\|^2/(2(m-1)^2)}
                    \le(1-e^{-cR^2\eta})^{-s}.
 \end{aligned}
~~~

The second line uses the probability $`p_0^{|\mathop{\mathrm{supp}}v|}`$ of retaining that support. The last estimate is the [stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) applied to $L/Q$, with absolute $c>0$. Set $\eta=6\ln R/(cR^2)$. Then $s-d\ll s(\ln R)/R^2\ll_C s(\ln j)/j^{c_C}$, proving (9).

Consequently a sufficient condition for uniform growth is the following. At each sufficiently large $j$ find one pair as in (2), one allowed progression and one mask of size $s>0$ on it for which **every** subset with at least $(1-1/\ln j)s$ sites has a binary collision. The collisions may have different sums, and no prescribed number of representations of any single sum is required. Establishing the existence of such a mask remains open.
