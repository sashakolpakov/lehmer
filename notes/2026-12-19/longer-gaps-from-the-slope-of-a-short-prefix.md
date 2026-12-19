# Longer gaps from the slope of a short prefix

At any small-rate minimizing pair we bound the **relative** decrease of the global minimum from the peak probability at any short prefix. The bound uses the small log measure forced by the full word a second time in the prefix estimate.

For the square root test at prefix length $\lfloor 2^j/j^3\rfloor$, it allows gaps of order $\tfrac12\log_2 j$ between successes. We also give an Abel bound that permits occasional longer gaps. A single collision can still count as a success on a sufficiently short prefix.

## An upper bound at every short prefix

Put $n=2^j$. For each length $w$, take the minimum Shannon entropy per bit, measured in nats, for a binary sum on consecutive powers starting at one at a prime of bit length $w^2$ and a multiplier of order at least $w^2$. Denote this minimum at $w=2^i$ by $a_i$. Select a minimizing pair at $2n$ and fix it. For $1\le u\le 2n$ write

~~~math
  c_u=-\frac1u\ln\max_y
       \Pr\left(\sum_{0\le i\lt u} X_i x^i = y\bmod p\right)
~~~

for independent fair bits $X_i$ at this pair. Put

~~~math
    a=a_{j+1},\qquad L=1+\ln(1/a),\qquad L_u=1+\ln(1/c_u).
~~~

Let $T_j$ be the conditional entropy of the first half sum given the full sum, and let $N_j$ be the least list size per total giving probability at least $1/2$ of recovering that half sum.

**Proposition.** For all sufficiently large $j$ and sufficiently small $a$ and $c_u$, with absolute constants,

~~~math
 \boxed{\displaystyle
     0\le\ln\frac{a_j}{a_{j+1}}
       \le\frac{\max(T_j,\ln N_j)}{2na}
       \ll \frac un\,\frac{j^{3/2}c_u}{\sqrt a\, L\sqrt{L_u}} .}          \tag{1}
~~~

In particular if $c_u\ll\sqrt a$, then the right hand side is $O((u/n)(j/L)^{3/2})$. More generally, before inserting the upper bound on the discriminant loss, the factor $j^{3/2}$ can be replaced by $j\sqrt{\rho(P)}$ with $P$ as below.

### Proof

Use the [native minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) to lift the binary partition to a nontorsion algebraic unit $\alpha$ of degree $d$, minimal polynomial $P$ and log measure $H$. The same labeled partition holds at all prefix lengths by fixing the unused bits. Write $h_w$ for the entropy at this unit. Then $h_{2n}=2na$ and $h_n\ge n a_j$. Hence $T_j=2h_n-h_{2n}\ge 2n(a_j-a)$. The first inequality on the right in (1) follows from $\ln t\le t-1$ and monotonicity of the rates.

For the native prefix let $\lambda_u$ be the minimum log covolume per rank over nonzero sublattices of the integer relations on the first $u$ powers. Take infinity if there are no such relations. The [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
              \min(\ln\sqrt2,\lambda_u)\le48c_u .
~~~

Indeed in the lattice minimum, each occupied rank costs at least $\lambda_u$ and every omitted rank costs $\ln\sqrt2$. Also $H\le\lambda_u$. To see this, put an integral lattice basis in increasing degree order by unimodular row operations. Orthogonalizing preserves every leading coefficient. Each orthogonalized vector is still a real multiple of $P$ in the polynomial ring and has a nonzero integer leading coefficient. Its norm is at least $e^H$ by Jensen and Parseval. The product of these lengths is the covolume.

At full length $c_{2n}\le a$, so $H\le 48a$ for $a$ small. At the prefix $\lambda_u\le48c_u$ and $u>d$, since a shorter or equal width would give an injective binary sum. Use the [small slope estimate (2)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) at this native prefix, with no condition on ratios of conjugates. Its hypothesis $\lambda_u\le c_0\ln(1/H)$ holds for small $a,c_u$. For the discriminant loss it gives

~~~math
 \begin{aligned}
  \rho(P)&=\frac12\ln d-\frac{\ln|\mathrm{disc}(P)|}{2d}+H
     \\ &\gg \frac{(1+\ln(1/\lambda_u))(\ln(1/H))^2}
                    {H(u/d)^2\lambda_u^2}.
 \end{aligned}
~~~

Since $\rho(P)\le\tfrac12\ln d+H\ll j$, this yields

~~~math
          \frac du\ll \frac{c_u\sqrt{a\rho(P)}}{L\sqrt{L_u}}
                    \ll \frac{c_u\sqrt{aj}}{L\sqrt{L_u}}.                  \tag{2}
~~~

Here $d\le 2na/\ln2<n$ from injectivity through degree $d$. Finally the [ellipsoid estimate through (4)](the-median-half-list-from-initial-angular-moments.md#from-the-ellipsoid-to-the-shifts) and [Vandermonde bound (2)](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) give $\max(T_j,\ln N_j)\ll dj$. Substitution proves (1).

## An Abel estimate allowing longer runs of failures

Keep the integer statistic of the [run test](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient). Namely at the chosen pair let $k_w(y)$ count the length-$`w`$ words giving sum $y$, and put $e_w=w-\lfloor\log_2\max_y k_w(y)\rfloor$. Take $j\ge16$ and define

~~~math
       s=\lfloor\log_2 j\rfloor,\qquad
       U=\lfloor n/j^3\rfloor,\qquad
       v=\max(1,\lfloor n s^{3/2}/j^{11/2}\rfloor).
~~~

Fix a positive integer $K$. Call $j$ successful if

~~~math
       (2n)e_U^2\le K U^2e_{2n}
               \qquad\text{or}\qquad \max_y k_v(y)\ge2.                 \tag{3}
~~~

The first comparison is unchanged. The length $v$ in the second comparison is shorter than in the original test. We may omit this second comparison entirely. Set $b_{15}=1$ and

~~~math
     b_j=\begin{cases}
            1&\text{on success},
            \\ \min(j^2,2b_{j-1})&\text{otherwise},
          \end{cases}
          \qquad F_K(z)=\sum_{j\ge16} b_j z^j .
~~~

**Theorem.** Uniform exponential growth of ordinary binary subset sums is equivalent to the existence of a fixed $K$ such that

~~~math
   \boxed{\displaystyle
          (1-z)F_K(z)
              =o\left(\frac{\ln^{3/2}(1/(1-z))}{\sqrt{1-z}}\right)
                       \qquad(z\uparrow 1).}                            \tag{4}
~~~

Uniform growth here means that some $\delta>0$ gives at least $e^{\delta m}$ distinct ordinary binary sums on the first $m$ powers of every multiplier of order at least $m$ at every sufficiently large prime of bit length $m$. We have not proved (4).

### What each success saves

Suppose uniform growth fails. The [minimum theorem and entropy lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) give

~~~math
            a_j\to0,\qquad a_j\gg(\ln j/j)^3.
~~~

At a success of the first kind, $c_U\ll_K \sqrt a$, since

~~~math
     c_w\le (\ln2)e_w/w\le c_w+(\ln2)/w,\qquad c_{2n}\le a .
~~~

In particular $d<U$ eventually on these successes by injectivity through degree $d$. Apply (1) at $U$. At a success of the second kind $d<v$ and the upper bound $O(dj)$ on the half entropy gives

~~~math
       \frac{a_j-a}{a}
          \ll\frac{vj}{na}
          \ll\frac{1}{j^{3/2}(\ln j)^{3/2}} .
~~~

Thus at **every** sufficiently large successful index we have both

~~~math
   \boxed{\displaystyle
        a_j-a_{j+1}\ll j^{-2},\qquad
        \frac{a_j-a_{j+1}}{a_{j+1}}
                     \ll_K \frac1{j^{3/2}L^{3/2}}.}                    \tag{5}
~~~

The first bound follows from $d<U$ and the half entropy bound in either case. The second uses the middle part of (1) at a success of the first kind and $L\ll\ln j$ at one of the second kind.

### Two summations over runs

Put $B(M)=\sum_{16\le j\le M} b_j$. Suppose first that we have even just the big-O estimate corresponding to (4). Taking $z=e^{-1/M}$ and using positivity gives

~~~math
          B(M)\le e F_K(e^{-1/M})\ll M^{3/2}(\ln M)^{3/2}.               \tag{6}
~~~

Consequently $b_j<j^2$ eventually, so the cap becomes inactive. For every sufficiently large $i$ the next success $k=k(i)$, including $i$ itself if successful, satisfies $i\le k\le 2i$. Otherwise the doublings would violate the bound on $b_{2i}$.

For $J\le i<2J$ the [dyadic concavity inequality (4)](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#why-the-logarithmic-loss-still-permits-an-exact-test) gives

~~~math
          a_i-a_{i+1}\le 2^{k-i}(a_k-a_{k+1}),\qquad
          \sum_{J\le i<2J}2^{k(i)-i}\le 2B(4J).
~~~

Indeed for a given next success $k$ the weights sum to at most $2b_{k-1}$ by the geometric series, and distinct next successes use distinct terms. Apply the first bound of (5). We obtain

~~~math
          a_J-a_{2J}\ll J^{-2}B(4J)\ll J^{-1/2}(\ln J)^{3/2}.
~~~

Sum over successive doublings using $a_j\to0$. Thus

~~~math
          a_J\ll J^{-1/2}(\ln J)^{3/2},\qquad
                 1+\ln(1/a_J)\gg\ln J.                                 \tag{7}
~~~

This first summation is needed to put a lower bound on $L$ in the second part of (5).

Now use $a_{i+1}\ge a_{k+1}$ and apply the second estimate of (5). It follows that

~~~math
          \ln(a_J/a_{2J})
             \ll_K\frac{B(4J)}{J^{3/2}(\ln J)^{3/2}} .                  \tag{8}
~~~

The constant here may also depend on (6). If (4) held, (6) would be a little-oh estimate. Thus (8) would tend to zero. Taking $J$ through powers of two and adding gives $\ln(1/a_J)=o(\ln J)$ along these powers, contradicting (7). Conversely uniform growth bounds the $a_j$ away from zero. Since $96c_{2n}\ge a$ by the binary atom comparison, some fixed $K$ gives eventual successes of the first kind, proving (4).

## A tradeoff with prefix length

For any fixed $5/2\le A\le3$, replace the lengths in (3) by

~~~math
         U=\lfloor n/j^A\rfloor,\qquad
         v=\max(1,\lfloor n s^{3/2}/j^{A+5/2}\rfloor).
~~~

Using the corresponding series, the equivalent estimate is

~~~math
        (1-z)F_K(z)
           =o\left((1-z)^{5/2-A}\ln^{3/2}(1/(1-z))\right).              \tag{9}
~~~

Indeed on successes the bounds in (5) both acquire a factor $j^{3-A}$. The big-O assumption now gives $B(M)\ll M^{A-3/2}(\ln M)^{3/2}$, still making the cap inactive. The first summation is bounded by $J^{1-A}B(4J)$, giving exactly (7) again. In the second summation the denominator in (8) becomes $J^{A-3/2}(\ln J)^{3/2}$, giving the same contradiction under (9). The converse again follows from eventual success.

For example at $A=5/2$ we can seek the square root comparison at the **longer** prefix $\lfloor n/j^{5/2}\rfloor$. Taking $A=3$ instead gives more room between successful indices, as follows.

## A sparse sequence

At $A=3$ it suffices to have (3) at a sequence of indices $j_r$ with successive gaps $g_r=j_{r+1}-j_r$ satisfying

~~~math
        g_r\le \tfrac12\log_2 j_r+
                   \tfrac52\log_2\ln j_r-w(j_r),
                  \qquad w(j)\longrightarrow+\infty.                    \tag{10}
~~~

Indeed a block beginning at a success costs at most $2^{g_r}-1$ in $B$. Its cost per index is $o(\sqrt{j_r}(\ln j_r)^{3/2})$. For $g_r\ge\tfrac14\log_2 j_r$ use the denominator $g_r$ and (10), and for smaller gaps use $2^{g_r}\le j_r^{1/4}$. The last incomplete block through $M$ costs at most $O(\sqrt M(\ln M)^{5/2})$. Thus $B(M)=o(M^{3/2}(\ln M)^{3/2})$, which implies (4).

For the Abel implication, write $F_K(z)=(1-z)\sum_{M\ge16}B(M)z^M$ and put $Z=1/(1-z)$. The part through $M\le Z$ is $o(Z^{3/2}(\ln Z)^{3/2})$ by monotonicity of $B$. For $2^l Z<M\le 2^{l+1}Z$ use $z^M\le e^{-2^l}$. After division by $Z^{3/2}(\ln Z)^{3/2}$ the block costs at most a common $o(1)$ times $O(2^{5l/2}(1+l)^{3/2}e^{-2^l})$. Summation proves (4).

## The whole prefix profile at the cubic rate

There is a two-sided consequence when the selected minimum is within a fixed factor of the unconditional lower bound. Consider any sequence of indices with

~~~math
                 a\asymp(\ln j/j)^3 .                                  \tag{11}
~~~

In particular, (11) holds at every sufficiently large index if growth fails but the Abel ratio for the [original test with its original second length](an-abel-test-counting-runs-of-missing-short-fibers.md#crossing-runs-of-failures) has finite limsup. All constants below may depend on the constants of (11).

For any fixed $\epsilon>0$, at every sufficiently large such index,

~~~math
 \boxed{\begin{aligned}
       T_j&\asymp d j,
       \\ u c_u&\asymp_\epsilon h_u\asymp_\epsilon ua+d j
                 &&(d j^{1+\epsilon}\le u\le2n).
 \end{aligned}}                                                        \tag{12}
~~~

The logarithm of the number of distinct sums is comparable to the same expression. In the other direction, on every nonempty mask of sites inside a prefix of length $o(dj/\sqrt{\ln j})$ the negative log peak **per retained bit** is $\ln2-o(1)$, uniformly over all masks.

To see the entropy comparison in (12), first $h_u\ge ua$ by decreasing increments and $h_u\le96u c_u$ by the binary atom comparison. If $c_u\le j^{-\epsilon}$, estimate (2) gives $d/u\ll_\epsilon c_u/j$ since $L\gg\ln j$ and $L_u\ge\epsilon\ln j$. Otherwise $d j/u\le j^{-\epsilon}<c_u$. For the upper bound use the [finite entropy estimate (8)](a-shorter-prefix-upper-bound-for-the-list-at-a-minimizing-multiplier.md#a-second-positive-factor-gives-a-faster-decrease) to obtain $h_u\le uH+O(dj)$, and recall $H\le48a$. The assertion for the log count follows from the same atom comparison.

For the first line of (12), estimate (2) at $u=2n$ gives $d/n\ll (\ln j)^3/j^4$. Thus $w=d j^2\le n$ eventually, and the second line at $\epsilon=1$ gives $h_w\gg dj$. By decreasing increments, if $s_i=h_i-h_{i-1}$ then

~~~math
          T_j=\sum_{i=1}^n(s_i-s_{n+i})
               \ge h_w-2wa\gg dj,
~~~

because $s_{n+i}\le h_n/n\le2a$ and $ja\to0$. The upper bound was proved before (2).

For the mask assertion use the [general slope bound (1) and its Gaussian consequence](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#consequences-for-ordinary-binary-sums). The angular energy parameter there is $O(\rho(P))=O(j)$. Thus for $u>d$,

~~~math
               \lambda_u\gg
                  \min\left(\ln j,\frac{(dj/u)^2}{\ln j}\right).
~~~

This tends to infinity in the stated range. The Gaussian count therefore bounds each fiber on any mask of $m$ sites by $\exp(o(m))$. For $u\le d$ use injectivity.

### Which indices supply this estimate at the tested prefix

Suppose (11) holds at every sufficiently large index. For each fixed $0<\epsilon<1$ and every large $J$, all but $O_\epsilon(J^\epsilon(\ln J)^3)$ indices $j\in[J,2J]$ satisfy the second line of (12) at $u=U=\lfloor n/j^3\rfloor$. In particular on these indices

~~~math
                   U c_U\asymp_\epsilon Ua+T_j .                       \tag{13}
~~~

Indeed if $U<d j^{1+\epsilon}$ then $d/n\gg j^{-4-\epsilon}$, hence $T_j/n\gg j^{-3-\epsilon}$ by (12). The dyadic concavity inequality gives $T_j/(2n)\le 2(a_{j+1}-a_{j+2})$, whose sum over the block is at most $2a_{J+1}\ll(\ln J)^3/J^3$. This proves the claimed count.
