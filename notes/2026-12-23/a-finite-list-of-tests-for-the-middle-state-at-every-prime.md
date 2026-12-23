# A finite list of tests for the middle state at every prime

## A bound on the states that survive

Take an odd prime $p$ of $N\ge3$ bits and $x$ of order at least $N$. Work inside this one prime cycle at the lengths $n=2^i$ for $`0\le i<J=\lfloor\log_2 N\rfloor`$. Use

~~~math
 \begin{aligned}
    A_n&=\sum_{j=0}^{n-1}\{0,x^j\},\quad A=A_n,\quad C=A-A,
         \qquad D=\{u\in C:x^n u\in C\},
    \\ S&=S_n=\ln|A_n|,\quad s_i=S/n,\quad \ell_i=\ln(1/s_i),
       \qquad Z_i=2S_n-S_{2n},\quad b_i=\ln|D|.
 \end{aligned}
~~~

Each $u\in D$ has signed representations on both $[-n,0)$ and $[0,n)$. These are the possible states at the middle cut of a binary collision. Include zero.

Use the [two explicit polynomials](two-explicit-polynomials-for-the-abel-sum-of-binary-counts.md#a-deterministic-map-on-triples). To recall their construction, put $`P_1=Q_1=1`$ and

~~~math
            P_{2k}=P_k+T^k Q_k,\qquad Q_{2k}=P_k-T^k Q_k .
~~~

For $k$ a power of two, $2k\le n$, use the reversal $`P_k^*(T)=T^{k-1}P_k(1/T)`$ and similarly for $`Q_k`$. Form

~~~math
     U_k=P_k+T^{n-k}Q_k^*,\qquad V_k=Q_k-T^{n-k}P_k^*.
~~~

Define the test at $k$ by keeping the states

~~~math
           D(k)=\{u\in D:U_k(x)u,\ V_k(x)u\in C\}.
~~~

For $i\ge16$ start with $`a=\lfloor\log_2(n/i^3)\rfloor`$. Record $2^a$, replace $a$ by $\lfloor a/2\rfloor$ and continue until recording $1$. Call this list $`\mathcal K_i`$ and put

~~~math
                   b'_i=\min_{k\in\mathcal K_i}\ln|D(k)|.
~~~

For the finitely many small widths with $`i<16`$ use $`b'_i=b_i`$. There are $O(\ln(i+2))$ tests at width $2^i$. They use only the first and last $n/i^3$ positions at the large widths.

**Theorem.** For a sufficiently small absolute $\tau>0$ and some absolute $`C_1`$, uniformly over all these primes and multipliers,

~~~math
 \boxed{\displaystyle
    \sum_{\substack{i\lt J\\s_i\le\tau}}
        \frac{(b'_i-C_1 b_i/\ell_i)_+}{S_{2^i}}\ll1.}                  \tag{1}
~~~

The minimum can choose a different test at each length. The result also applies to the log count of states passing every test, since this is at most the minimum.

Here is the direct relevance of this estimate. With $`L=\ln(N/S_N)`$, we have

~~~math
 \boxed{\begin{aligned}
       \sum_{\substack{i\lt J\\s_i\le\tau}}\frac{b'_i}{S_{2^i}}
                                      &\ll\ln(2+L),
       \\ \sum_{\substack{i\lt J\\s_i\le\tau}}\frac{b_i}{S_{2^i}}
                                      &\asymp_\tau L
                          \qquad\text{for sufficiently large }L .
 \end{aligned}}                                                       \tag{2}
~~~

In particular, a reverse comparison $`b'_i\ge c b_i`$ for any fixed $c>0$ on the small-rate tail would imply uniform exponential growth. It suffices that this hold on a fixed positive fraction of the total weight $`b_i/S_{2^i}`$ along any putative sequence with $L\to\infty$. The upper bound (1) leaves this reverse comparison open.

## A common lift at the original prime size

Fix one of the large widths with $`s=s_i\le\tau`$. Suppress the index and write $`\ell=\ell_i`$, $`Z=Z_i`$, $e=Z/\ell$. Use the unit $\alpha$, its field $K$, and the algebraic binary sums $\mathcal A$ as in the [two-coordinate comparison (5)–(6)](reversal-products-and-folded-binary-sums-at-every-prime.md#two-coordinates-and-one-direction). Write $P$ for the minimal polynomial, $d$ for its degree, $H=\ln M(P)$ for its log Mahler measure and $X=S-nH\ge0$. Then $d\ll e$, $1\ll e$, $H\le s$, and

~~~math
       S\le\ln|\mathcal A|\le \ln|j\mathcal A|\le S+O_j(e)
                                           \qquad(j\ge1).
~~~

The same upper bound holds for $jA$. Subtracting one pair from the rest of a largest fiber of $A+x^n A$ gives $`b_i\ge Z`$. Conversely add all pairs $(x^n u,-u)$ with $u\in D$ to one representative per output, obtaining an injection into $(2A-A)^2$. Hence

~~~math
                         Z\le b_i\le Z+O(e).                           \tag{3}
~~~

For any $\beta,\gamma\in K$, the log size of the image of $\mathcal A^3$ under

~~~math
              (a,b,c)\longmapsto(a+\beta c,b+\gamma c)
~~~

is at least

~~~math
                2S+\min(S,H_K(1,\beta,\gamma))-O(e).                   \tag{4}
~~~

Here $`H_K`$ is the logarithmic height with local degree weights and no division by $d$. We detail why the [matrix height proof (1)](the-height-of-a-matrix-on-a-common-intersection.md#a-bound-for-all-linear-readings) applies. The scalar ordinary optimizer in the modular kernel is contained in the kernel at $\alpha$, since $P$ divides the gcd $G$ of its rows. In turn the kernel at $\alpha$ is contained in the modular kernel. Thus the same ordinary optimizer is greatest in rank for the algebraic problem. With codimension $`k_0`$ its [scalar bounds](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate) give

~~~math
             k_0\ll e,\qquad \ln|\mathcal A|-n\ln M(G)\ll Z.
~~~

In the [rational space construction (6)](the-height-of-a-matrix-on-a-common-intersection.md#a-rational-space-for-the-combined-map) the only scalar errors are therefore $`O(k_0+s^{1/48} Z)=O(e)`$ for the three channels. The [determinant argument (7)–(9)](the-height-of-a-matrix-on-a-common-intersection.md#a-determinant-with-entire-blocks-kept-together) and its limit use only these bounds and the binary count in the field. They require no simplicity of $P$ when the input set is $\mathcal A$ itself. The maximal minors are $1,\gamma,-\beta$, giving (4).

We claim that whenever $k$ is on the list and

~~~math
                          d\ln k\le 5 S,                               \tag{5}
~~~

the log size $`c_k`$ of the analogous prime image on $A^3$ with coefficients $`U_k(x),V_k(x)`$ satisfies

~~~math
         3S-c_k\le (X-\tfrac12 d\ln k)_++O(e+kH).                     \tag{6}
~~~

The unrestricted norm check on all triples at much larger primes is unnecessary here. Suppose $`3S-c_k>C_2 e`$, for an arbitrarily large fixed constant $`C_2`$, as otherwise (6) already holds. The support in either single channel has size at most $`\exp(c_k-S)`$, since the other free input has $`|A|`$ possible values. Thus each nonzero coefficient $\lambda$ has a lift of height at most $S+O(e)$ by the [same pair comparison (6)](reversal-products-and-folded-binary-sums-at-every-prime.md#two-coordinates-and-one-direction). Use the zero lift for zero.

These lifts must be $`U_k(\alpha)`$ and $`V_k(\alpha)`$. Each such value has height at most $nH+d\ln(2k)\le6S+O(e)$ by integrality, (5) and the coefficient one-norm. A nonzero difference from the indicated lift would reduce to zero and have height at most $`7S+O(e)<\ln p`$, contradicting the product formula for sufficiently small $\tau$. Further, each coordinate of the algebraic output has at most $\exp(O(e))$ preimages per residue **among its distinct values**. This follows by adding representatives for the residues to a largest reduction fiber in the coordinate sumset, using the log comparison (6) in the reversal note and the enlargement argument there. For zero coefficient it follows from the same argument on $\mathcal A$. Hence the entire image loses at most $O(e)$ in log size under reduction. Now apply (4) and the [complementary polynomial identities (4)–(5)](two-explicit-polynomials-for-the-abel-sum-of-binary-counts.md#the-simultaneous-height-of-the-two-coefficients), which give height at least $nH+\tfrac12 d\ln(k/2)-2kH$. This proves (6).

Finally the triples $`(-U_k(x)u,-V_k(x)u,u)`$ for $u\in D(k)$ belong to $C^3$ and give zero. Adding these triples to one representative per output gives

~~~math
                   \ln|D(k)|\le3S-c_k+O(e)                            \tag{7}
~~~

by the bound for $3A$. This step only uses the two signed tests on $u\in C$.

## Why a short list suffices

Use the first $k$ on the list satisfying (5). If it is not the initial size, the preceding size $k'$ satisfies $\ln k'\le2\ln k+\ln 2$. As $d\ll S/\ell$, for small enough $\tau$ we have

~~~math
             d\ln k\ge(5S-d\ln 2)/2\ge2S .
~~~

Thus the positive part in (6) vanishes. For the initial size $\ln k=\ln n-O(\ln i)$, use the [remainder determinant bound (6)](two-explicit-polynomials-for-the-abel-sum-of-binary-counts.md#choosing-the-block-size) on the lifted word, dropping the discriminant term. In particular

~~~math
                         X\le\tfrac12 d\ln n+O(d\ln(2n/d)).
~~~

If $`d<n/i^8`$, norm packing gives $X\le d\ln(1+2n)\ll S/i^2$ using the [degree floor](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) $`s_i\gg i^{-3}`$ as in (14) of the reversal note. Otherwise $\ln(2n/d)\ll\ln i$. If the positive part in (6) is nonzero, $d\ll X/i$ and this part is $O(X\ln i/i)$. Since $kH\le S/i^3$, (6)–(7) prove

~~~math
              b'_i\ll \frac{Z_i}{\ell_i}
                       +\frac{\ln i}{i}X+\frac S{i^2}.                \tag{8}
~~~

## Summing without any further prime selection

Put $`\Delta_i=\ln(s_i/s_{i+1})`$. We have $`0\le\Delta_i\le\ln2`$ by concatenation and monotonicity. Since $`s_i\gg i^{-3}`$ for all sufficiently large $i$ here, including trivially the indices above the cutoff,

~~~math
                    \sum_{i=0}^{v-1}\Delta_i\ll\ln(2+v)
                                       \qquad(1\le v\le J).           \tag{9}
~~~

Set $`a_i=\lceil3\log_2 i\rceil`$ at $i\ge16$. If $`i+a_i\le J`$ use the **same** prime and $`m=2^{i+a_i}`$. Every binary reading at $x$ is an image of one at $\alpha$, even at the later length. The elementary norm packing for the algebraic word yields

~~~math
         s_{i+a_i}\le H+d\ln(1+2m)/m\le H+O(s_i/i^2),
~~~

since $d\ll S$ and $m\ge n i^3$. It follows that

~~~math
                X/S\le\sum_{j=i}^{i+a_i-1}\Delta_j+O(i^{-2}).         \tag{10}
~~~

This comparison takes place independently for each selected lift.

Multiply by $\ln i/i$ and sum over the included indices. Each $`\Delta_j`$ occurs at most $O(\ln(2+j))$ times and always with $i\asymp j$. By (9) the sum of $`\Delta_j\ln^2(2+j)/(1+j)`$ is bounded absolutely, as is seen by grouping $j$ into doubling intervals. The last $O(\ln(2+J))$ indices at which (10) is unavailable contribute $O(1)$ by $X\le S$. This proves (1) by (3) and (8).

Finally $`Z_i/S=2(1-e^{-\Delta_i})\asymp\Delta_i`$, and $`\ell_J=L+O(1)`$ by comparing the final dyadic length with $N$. All omitted $`\Delta_i`$ together cost $`O_\tau(1)`$ by monotonicity. Thus (3) gives the second comparison in (2). For the first use (1) and

~~~math
             \sum_{\substack{i\lt J\\ s_i\le\tau}}\frac{b_i}{S_{2^i}\ell_i}
                       \ll\sum_{i\lt J}\frac{\Delta_i}{\ell_i}
                       \ll\ln(2+L)
~~~

by comparison with the integral of $1/t$ over consecutive intervals of bounded length. This completes the finite estimates.

## A simultaneous lower bound by packing blocks

Here we prove the reverse comparison for an initial range of test lengths, including every intermediate power of two. This part uses only finite sets. Write

~~~math
        \kappa_i=\ln\frac{|5A|}{|A|},\qquad
        D_{\le R}=\bigcap_{\substack{1\le k\le R\\k\text{ a power of two}}}D(k),
        \qquad b_i(R)=\ln|D_{\le R}|.
~~~

For every $1\le R\le n/2$ we have

~~~math
 \boxed{\displaystyle
        b_i(R)\ge Z_i-6(1+\lfloor\log_2 R\rfloor)\kappa_i
                           -8R s_i .}                                 \tag{11}
~~~

In fact (11) holds for any $x\ne0$, without any smallness assumption. We give the more general estimate for a sequence of additions and shifts.

Start from the coefficients $0,1,x^n$. At each step append $f=u\pm x^h v$ with $u,v$ already available and $`|h|\le n`$. After $r$ steps the log number of $z\in D$ for which $fz\in C$ for **every** coefficient on the list is at least

~~~math
                        Z_i-r\kappa_i-2s_i\sum |h|.                    \tag{12}
~~~

The shifts are counted once per step, even if a previously formed coefficient is used many times.

For $1\le h\le n$ let $`B\subseteq A_h`$ be maximal such that the translates $A+x^n b$, $b\in B$, are disjoint. Then

~~~math
                       |B|^{\lfloor n/h\rfloor}\le |A|.
~~~

Indeed all the block sums with digits in $B$ at positions $0,h,\ldots,(\lfloor n/h\rfloor-1)h$ belong to $A$. If two coincide, take their last differing block and shift it to position $n$. All earlier blocks now lie inside the preceding $n$ sites. This contradicts disjointness. By maximality $`x^n A_h\subseteq x^n B+C`$. Since $`x^h A\subseteq A+x^n A_h`$, we have

~~~math
           2A+x^h A\subseteq 3A+C+x^n B.
~~~

Here $3A+C$ is a translate of $5A$ by complementing words. For $`h<0`$ use the same packing with the word reversed. Indeed $`x^{n-1}A_n(x^{-1})=A_n(x)`$, with the same equality for the difference sets. For $h=0$ use $0\in C$. Thus

~~~math
             \ln|2A+x^h A|\le S+\kappa_i+2|h|s_i.                   \tag{13}
~~~

For $`a_0,z_0,a_1,\ldots,a_r\in A`$ form the outputs

~~~math
                 a_0+x^n z_0,\quad (a_j+f_j z_0)_{1\le j\le r}.
~~~

The first has log support $`2S-Z_i`$. For fixed earlier outputs each of $`uz_0,vz_0`$ belongs to a fixed translate of $A$. Indeed this holds at $0,1,x^n$, and for every earlier coefficient by its output equation and the central symmetry of $A$. The new output therefore lies in a translate of the set in (13). Summing the conditional bounds and subtracting from $(r+2)S$ bounds the log size of a largest full fiber from below by (12). On this fiber $`z_0`$ determines all the other inputs. Subtracting a fixed member gives the required distinct states.

To obtain (11), maintain $`P_k,Q_k`$ and $`R_k=x^{n-k}P_k^*(x), W_k=x^{n-k}Q_k^*(x)`$, with all polynomial values taken at $x$. The initial $`R_1=W_1`$ costs one shift by $-1$ from $x^n$. At each level form $`U_k=P_k+W_k`$ and $`V_k=Q_k-R_k`$. To double, use four steps,

~~~math
   P_k\pm x^k Q_k,\qquad R_k\pm x^{-k}W_k .
~~~

These give the four entries at $2k$ by reversal. Up to the last level $2^a\le R$ there are at most $6(a+1)$ steps with sum of absolute shifts at most $1+4(2^a-1)\le4R$. This proves (11).

## Where a loss would have to occur

Here $`\kappa_i\ll Z_i/\ell_i`$ by (5) of the [two-coordinate comparison](reversal-products-and-folded-binary-sums-at-every-prime.md#two-coordinates-and-one-direction). In particular (11) and (3) imply

~~~math
      0\le b_i-b_i(R)
           \ll \frac{\ln(2R)}{\ell_i} b_i+R s_i .                    \tag{14}
~~~

On any sequence with $L\to\infty$, choose $i$ from the sum in (2) with probability proportional to $`b_i/S_{2^i}`$. Take $\tau$ small enough that all selected indices are at least 16. For $`R_i=\min(n/2,\exp\sqrt{\ell_i})`$,

~~~math
 \boxed{\displaystyle
      \mathbb E\left(1-\frac{b_i(R_i)}{b_i}\right)\ll_\tau L^{-1/2},
              \qquad
      \mathbb E\frac{b'_i}{b_i}\ll_\tau\frac{\ln(2+L)}{L}.}            \tag{15}
~~~

Indeed $`\sum_i R_i/n`$ is bounded since $`\ell_i\ll\ln(2+i)`$, and
$`\sum \Delta_i/\sqrt{\ell_i}\ll\sqrt{1+L}`$ by the same integral comparison as in (2). The second bound is (2).

One can locate the loss beyond a fixed power of $`1/s_i`$. For some absolute $c>0$ and $`R_i^*=\min(n/2,s_i^{-c})`$, (14) gives

~~~math
                  b_i(R_i^*)\ge \tfrac34 b_i-O(R_i^*s_i)
~~~

on decreasing $c$ and $\tau$. Again $`\sum_i R_i^*/n`$ is bounded. Thus with probability tending to one, **all** the tests through $`s_i^{-c}`$ together retain at least half the original log count, while **one** listed test with $`s_i^{-c}<k\le n/i^3`$ retains at most $L^{-1/3}$ times that log count. This follows by Markov's inequality and (15), since the exceptional weight for the first assertion is $`O_\tau(1/L)`$. The cap on $`R_i^*`$ is inactive for all sufficiently large $i$, and bounded indices carry bounded total weight.

The same argument gives a quantitative necessary condition involving only addition. At $R=n/i^3$ we have $`b_i(R)\le b'_i`$, so (3) and (11) give

~~~math
 \boxed{\displaystyle
      \sum_{\substack{i\lt J\\s_i\le\tau}}
        \frac{(b_i-6(i+1)\kappa_i)_+}{S_{2^i}}
                          \ll_\tau\ln(2+L).}                          \tag{16}
~~~

The errors sum by (2), the bound on $`\sum b_i/(S_{2^i}\ell_i)`$ and convergence of $\sum i^{-3}$. In particular, to close the argument it would suffice to show that $`6(i+1)\kappa_i\le(1-\epsilon)b_i`$ on a fixed positive fraction of the indicated weight for some fixed $\epsilon>0$. The simultaneous lower bound does not establish that inequality.

## A single addition test on the middle states

There is a second way to obtain a necessary expansion. It involves no signed polynomials and uses only the set $D$ itself. To distinguish scalar dilation from a repeated sumset write $`y\cdot D=\{yu:u\in D\}`$, and define

~~~math
  g_i(y)=\ln\frac{|D+y\cdot D|}{|D|},\qquad
  a(i)=\lceil i/2+4\log_2 i+2\rceil .
~~~

At each small-rate length, for some absolute constant $`C_3`$,

~~~math
 \boxed{\displaystyle
   0\le b_i-\max_{1\le l\le a(i)}g_i(2^l)
      \le C_3\left(\frac{b_i}{\ell_i}+\frac{S}{i^4}\right).}         \tag{17}
~~~

In particular a sum of $1+2^{a(i)}$ copies of $D$ has log size at least $`2b_i`$ minus the error on the right. More importantly,

~~~math
 \boxed{\displaystyle
    \ln\frac{|\{u+2v:u,v\in D\}|}{|D|}
          \ge\frac{b_i-C_3(b_i/\ell_i+S/i^4)}{a(i)} .}              \tag{18}
~~~

For (18), Ruzsa's triangle inequality and $D=-D$ give $`g_i(yz)\le g_i(y)+g_i(z)`$ for nonzero scalars. Indeed fix a representation of each $w=u-yzv$ and add a free $t\in D$. The outputs $(u-yt,yt-yzv)$ recover $w$ and then $t$ and have at most $`|D+y\cdot D|\,|D+z\cdot D|`$ possibilities. Iterate with $y=2$.

To prove (17), take a positive integer $j$ with $d\ln j\le 5S$. Use the three coefficients $x^n,j,jx^n$ and let $c$ be the log size of the image

~~~math
           (a_1+x^n u,\ a_2+ju,\ a_3+jx^n u)
                            \qquad(a_1,a_2,a_3,u\in A).
~~~

Exactly as in (4)–(6), with four channels and rank three, we have

~~~math
                    4S-c\le(X-d\ln j)_++O(e).                        \tag{19}
~~~

Indeed the maximal minors up to sign at the lift are $1,\alpha^n,j,j\alpha^n$. The height of this list is **exactly** $nH+d\ln j$, since the coefficients are integral and the maximum absolute value at each embedding is $`j\max(1,|\sigma\alpha|^n)`$. For the comparison, if $`4S-c>C_2 e`$ each single channel has log support at most $c-2S$, and all three prescribed lifts have individual heights at most $6S$. Thus the same height and reduction-fiber argument works. Otherwise (19) already holds.

In a fiber of $(u,v)\mapsto u+jv$ on $D^2$, subtract a fixed member. The differences $z$ of the second entries are distinct, with $z,jz\in D-D$. Consequently

~~~math
             (-x^n z,-jz,-jx^n z,z)\in(2C)^4
~~~

and all these vectors give zero in (19). Add them to one representative per image in (19). As $A+2C$ is a translate of $5A$, the log size of the fiber is at most $4S-c+O(e)$. Thus

~~~math
                    b_i-g_i(j)\le(X-d\ln j)_++O(e).                   \tag{20}
~~~

Take $l$ maximal in $[1,a(i)]$ with $`d\,l\ln2\le5S`$. This is possible since $`d\ll S/\ell_i`$. If $`l<a(i)`$ then $`d\,l\ln2>5S-d\ln2>S`$. Otherwise for $d\ge n/i^8$ the determinant bound used in (8) gives

~~~math
  X\le\tfrac d2\ln n+\tfrac d2\ln(\exp(1)n/d)+d\ln2
                        \le d\,a(i)\ln2 .
~~~

For $`d<n/i^8`$ use $X\le d\ln(1+2n)\ll S/i^4$ by the degree floor. Substitution of $j=2^l$ in (20) proves (17).

In the probability measure of (15), for **every** fixed $\epsilon>0$ we obtain

~~~math
       \Pr\left(i\,g_i(2)<(2-\epsilon)b_i\right)
                                           \ll_{\epsilon,\tau}1/L.    \tag{21}
~~~

Indeed one may omit bounded $i$ and bounded $`\ell_i`$ at a total unnormalized cost $`O_\epsilon(1)`$ by (3) and telescoping. For the remaining indices $a(i)/i$ is arbitrarily close to $1/2$ and $`C_3/\ell_i`$ arbitrarily small. Thus the event in (21) implies $`b_i\ll_\epsilon S/i^4`$, also of bounded total weight.

At the same time $`g_i(2)\ll b_i/\ell_i`$ by $D+2\cdot D\subseteq 3D$ and (3), adding $(x^n u,-u)$ for $u\in3D$ to representatives as there. So the single addition cost can be small relative to $`b_i`$. What would suffice is a strict improvement below $`2b_i/i`$ by a fixed fraction on a positive fraction of the weight, for some $`0<\epsilon<2`$ in (21). The upper bound just given does not reach that scale.

## Expansion against every subset

One can replace the scalar dilation in the final test by ordinary addition. Put

~~~math
        \mu_i=\min_{\varnothing\ne B\subseteq D}
                       \ln\frac{|B+D|}{|B|},\qquad
        a_3(i)=\left\lceil\frac{i/2+4\log_2 i+2}{\log_2 3}\right\rceil .
~~~

Then

~~~math
 \boxed{\displaystyle
          3a_3(i)\mu_i
                 \ge b_i-O\left(\frac{b_i}{\ell_i}+\frac S{i^4}\right).} \tag{22}
~~~

In particular, set $`\lambda=2\log_2(3)/3>1`$. For any fixed $\epsilon>0$,

~~~math
     \sum_{\substack{i\lt J,\ s_i\le\tau
                \\ i\mu_i\lt(\lambda-\epsilon)b_i}}
                 \frac{b_i}{S_{2^i}}\ll_{\epsilon,\tau}1.             \tag{23}
~~~

This is the same summation as in (21). Taking $B=D$ gives (23) with $`\ln(|D+D|/|D|)`$ in place of $`\mu_i`$ as well.

Here is a more general observation. For $r=2,3$ put $`a_2(i)=a(i)`$ and let $l$ be maximal with $`1\le l\le a_r(i)`$ and $`d\,l\ln r\le 5S`$. As in (17), such an $l$ exists and $`(X-d\,l\ln r)_+\ll S/i^4`$. Write $`E=b_i/\ell_i+S/i^4`$. Every fiber of $(u,v)\mapsto u\pm r^l v$ on $D^2$ has log size $O(E)$ by the proof of (20) and $D=-D$.

On $D^{l+1}$ consider the $l$ outputs

~~~math
                   u_j+r u_{j-1}\qquad(1\le j\le l).
~~~

They determine $`u_l-(-r)^l u_0`$ by cancellation. There are at most $\exp(O(E))$ choices of the two endpoints and each choice determines the whole tuple. Consequently, for every nonempty $B\subseteq T\subseteq D$, taking $`u_0\in T`$ and $`u_1,\ldots,u_l\in B`$ gives

~~~math
                 |T|\, |B|^l\le \exp(O(E)) |B+r\cdot T|^l .
~~~

In entropy form, for independent random variables $U,V$ with any common law on $D$, using natural logarithms and Shannon entropy $\mathsf H$,

~~~math
              a_r(i)\big(\mathsf H(U+rV)-\mathsf H(U)\big)
                             \ge\mathsf H(U)-O(E).
~~~

Indeed take independent inputs with this law. Conditional on the outputs, their joint entropy is $O(E)$ by the fiber bound. The entropy of the outputs is at most the sum of their individual entropies, and the single-output entropy gain is nonnegative by conditioning on $V$.

To deduce (22), take $B$ attaining the minimum and put $`K_0=\exp(\mu_i)`$. The elementary minimum-growth argument gives

~~~math
                       |B+Y+D|\le K_0 |B+Y|
~~~

for any finite $Y$. To see this, insert the translates $B+y$ one by one. If the part of the next translate already present is $B'+y$, its addition increases the left side by at most $`|B+D|-|B'+D|\le K_0(|B|-|B'|)`$ by minimality. Summing gives the assertion, allowing $B'=\varnothing$.

Consequently $`|B+3\cdot D|\le |B+3D|\le K_0^3 |B|`$. Apply the tuple estimate with $r=3$ and $T=D$ to get $`b_i\le3l\mu_i+O(E)`$, proving (22). The argument works for each $T\subseteq D$ in place of $D$ with numerator $`\ln|T|`$ and the same error $O(E)$, for $T$ nonempty.

Consequently the following is a sufficient condition for uniform exponential growth. At lengths carrying a fixed positive fraction of the weight in (2), exhibit just **one** nonempty $B\subseteq D$ with

~~~math
                  |B+D|\le |B|\, |D|^{1/i}.                           \tag{24}
~~~

Indeed the weights of all such lengths have bounded sum by (23), for example with $\epsilon=(\lambda-1)/2$. The comparison (2) would then bound $L$ uniformly. No estimate here establishes the required frequency of (24).
