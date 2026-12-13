# Which multipliers can have many long doubling runs in one Fourier interval?

Let $n=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$, and $U(h)=\prod_{j<n}|\cos(\pi hx^j/p)|$. Fix $0<a<1$, $0<w\le1$, and write $R$ for the number of frequencies satisfying $U(2^ih)\ge p^{-a}e^{-w}$ for every $0\le i<k$. This upper-tail count includes every complete run in the prescribed one-sided band at $p^{-a}$. Put $`B=\#\{h:U(h)\ge1/2\}`$. For an integer $q\ge2$ let $S_q$ be the full width-$`n`$ support with digits $0,\ldots,q-1$.

There are positive constants $c_a,C_a$ such that, at every sufficiently large prime, for every $x$ and $C_a\log(2n)\le k\le n$, one can take $q=\lfloor \exp(c_a k)/4\rfloor\ge n+1$ and obtain
```math
             \frac{R}{p}\le |S_q|^{-c'_a}
                    \ll_a (B/p)^{c'_a}.                               \tag{1}
```
In particular every multiplier with $B\le p^{1-\eta}$ satisfies a fixed power saving $R\ll_a p^{1-c'_a\eta}$ at $k=\lfloor n^{1/4}\rfloor$. The threshold $B$ and the run count refer to the same multiplier at the same prime.

Let $\Delta=\log(p/R)$. If $\Delta\le c''_a\log p$ for a sufficiently small positive constant, there is a monic irreducible unit polynomial $P$ vanishing at $x$ modulo $p$, of degree $d$ and log Mahler measure $H$, with
```math
                          nH+kd\ll_a\Delta.                             \tag{2}
```
The entire labeled partition of $q$-digit words at $x$ is its partition at any root of $P$. The unit is nontorsion whenever $`\varphi(\mathop{\mathrm{ord}}_p x)>d`$, in particular at the order cutoff $(\log_2p)^2$. A sequence with $R=p^{1-o(1)}$ thus requires $H=o(1)$, $d=o(n/k)$ and $B=p^{1-o(1)}$. The uniform bound when both counts are this large remains open. [Growing-run lower examples and Lehmer equivalence](when-a-doubling-orbit-stays-in-one-fourier-interval.md)

## A positive fraction of the phases is exponentially small

Set $a'=(1+a)/2$, so $a\log p+w\le a'n\log2$ at large $p$. For $u\in\mathbb R/\mathbb Z$ let $Y(u)=\log|\sin(\pi2^ku)/\sin(\pi u)|$, using $k\log2$ at zero. On the odd prime grid the numerator at a nonzero site is nonzero. The dyadic cosine product and the run condition give
```math
  \sum_{j\lt n}Y(hx^j/p)\ge(1-a')nk\log2,\qquad Y(u)\le k\log2 .
```
The pointwise cap follows by iterating the double-angle identity. Choose $c_a=(1-a')\log2/2$. At least $\tau_a n$ of the sites have $Y\ge c_a k$ for a positive constant $\tau_a$, since the sum is at least $2c_a nk$. Each such site has $`\|hx^j/p\|_{\mathbb R/\mathbb Z}\le e^{-c_a k}/2`$, by $`|\sin\pi u|\ge2\|u\|`$. Bounding the uncapped negative logarithm of the sine alone only yields a bound exponential in the run length. [Single-sine estimate for all multipliers](which-multiplicative-returns-cost-a-power-in-a-shrinking-fourier-annulus.md#consecutive-doublings-at-an-arbitrary-multiplier)

Write $b=b_q$ for the largest number of positions on which all $q$-digit sums are distinct. Translate one such set by each shift from $1-n$ to $n-1$, retaining the indices in $[0,n)$. The translated subsets still have distinct sums, and every position belongs to exactly $b$ of them. For a frequency in the run, a fraction at least $\tau_a/4$ of these shifts therefore carry at least $\tau_a b/4$ of its small phases.

For any $r$ selected positions in a translated subset, the normalized kernel product
```math
      \prod_j \left|q^{-1}\sum_{t=0}^{q-1}e^{2\pi i t hx^j/p}\right|^2
```
has mean $q^{-r}$ by orthogonality and the distinctness of sums. At one of the small phases the corresponding factor is at least $1/2$, since $`q\|hx^j/p\|\le1/8`$. A union over at most $2^b$ selections of $r=\lceil\tau_a b/4\rceil$ sites, followed by averaging the shifts, gives
```math
         R/p\le(4/\tau_a)2^b(2/q)^{\lceil\tau_a b/4\rceil}
                \le \exp(-c'''_a k b).                               \tag{3}
```

## Why the growing-digit rank controls the full partition

For the next argument let $n+1\le q<p$ be arbitrary and $L=\log(2qn)$. Uniformly in $p,x,q$ at natural width,
```math
                          b_q\log q\le\log|S_q|\ll b_q\log q.          \tag{4}
```
The first inequality counts words on an independent set. Since $L\asymp\log q$, the second follows from $|S_q|\le p$ if $b_q L>(\log p)/1000$. Suppose henceforth $b_q L\le(\log p)/1000$ and abbreviate $b=b_q$. We have $1\le b<n$, since $q^n>p$. The first $b+1$ sites already give a nonzero polynomial $F$ vanishing at $x$ with degree at most $b$ and integer coefficients of magnitude below $q$. Its content is prime to $p$, and $`M(F)\le\|F\|_2\le q\sqrt n`$. Choose any primitive irreducible factor $P$ marking $x$, with leading coefficient positive. Then $d=\deg P\le b$, $H=\log M(P)\le L$, and its roots are nonzero.

If $H>0$, put $m=\min(n,\lfloor\log p/(4H)\rfloor)$. Every $q$-digit relation through width $m$ holds at a root $\alpha$ of $P$ if and only if it holds at $x$. Indeed for any word difference $W$ of this width with $W(\alpha)\ne0$ the nonzero integer resultant has
```math
       \log|\mathop{\mathrm{Res}}(P,W)|\le d\log(qn)+(m-1)H<\log p.
```
This bound includes the leading coefficient of $P$ through its Mahler measure. A common modular root would force divisibility by $p$.

To extend the comparison, choose the first power of two $j$ for which $(j/e)H\ge L$, with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]$. At each doubling $j/e$ stays fixed or doubles, since adjoining a square root has degree at most two. Since $e\le d$, the first crossing exists and $jH\le2eL$. Moreover $\log M(\alpha^j)=(j/e)H$ by the power law for the absolute Weil height. These assertions apply before monicity or the unit condition on $P$ has been proved.

No nonzero integer $q$-digit difference of width at most $n$ can vanish at $\alpha^j$, because its Mahler measure is at most $q\sqrt n<e^L$. When $j\le m$, on the positions $ji+s$ with $0\le i<\lfloor m/j\rfloor$ and $0\le s<e$ all $q$-digit sums at $\alpha$ are distinct. Indeed $1,\ldots,\alpha^{e-1}$ are independent over $\mathbb Q(\alpha^j)$, so a relation would vanish on each residue class separately. These indices fit the window since $e\le j$. Their finite-field sums are distinct by the width-$`m`$ comparison, hence $b\ge e\lfloor m/j\rfloor\ge em/(2j)$. This gives $mH\le4bL$. When $j>m$, the direct bound $mH<jH\le2eL\le2bL$ works instead. If $m<n$, however, $mH\ge(\log p)/4-H>4bL$ by our assumption. This proves $m=n$. [Dyadic power and independent residue classes for the binary alphabet](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md#erasing-positions-from-prescribed-supports)

Thus $nH\le4bL$. If $H=0$, the same full-width resultant comparison holds immediately. In either case $H<\log2$ at natural width. Both extreme coefficients of the primitive $P$ are nonzero integers with magnitude at most $M(P)<2$, so $P$ is monic and its roots are units. If $P$ were cyclotomic of conductor $v$, the modular order would divide $v$, giving $`\varphi(\mathop{\mathrm{ord}}_p x)\le\varphi(v)=d`$.

For these units the native full $q$-digit support has size at most $(Cqn)^d e^{(n-1)H}$. To see this, scale each embedding by $\max(1,|\sigma\alpha|)^{-(n-1)}$. The sums lie in a box of radius $qn$, and the nonzero integral norm of an algebraic difference gives separation at least $M^{-(n-1)/d}$ in maximum embedding modulus, with $M=M(P)$. Packing in real dimension $d$ gives the bound with an absolute $C$. Thus $\log|S_q|\ll bL$ as claimed. Equations (3) and (4) give the first bound of (1), and the small-rank argument gives (2).

Finally, the sum of $n$ independent binary words has at most $|S_q|$ distinct values since $q\ge n+1$. Its collision probability is at least $1/|S_q|$ and equals $p^{-1}\sum_h U(h)^{2n}$. Removing $U(h)<1/2$ costs at most $4^{-n}\le p^{-2}$. Therefore $B/p\ge(1-1/p)/|S_q|$, proving the last part of (1) for every multiplier.

## A single near-perfect amplitude threshold at the dyadic resolution

Put $t_k=\exp(-4^{-k}/100)$ and $`B_*=\#\{h:U(h)\ge t_k\}`$. The joint upper-tail count defined at the start obeys
```math
            c_a^*\log(p/B_*)\le\log(p/R)\le\log(p/B_*).               \tag{5}
```
For a run in the prescribed thin band, the left inequality still holds with its count in place of $R$ (and an empty band has zero count). Thus $`B_*\le p^{1-\eta}`$ suffices for a fixed power saving for the prescribed band. This applies in particular whenever every nontrivial amplitude is below $t_k$.

In fact $U(h)\ge t_k$ implies that the centered phase vector has squared norm at most $2\cdot4^{-k}/(100\pi^2)$, by $\log\cos u\le-u^2/2$. Multiplying by $2^i$ for $i<k$ leaves each reading inside $[-1/8,1/8]$ and the sum of their squared readings bounded by a small absolute constant. The quadratic upper bound for $-\log|\cos\pi v|$ there gives $-\log U(2^i h)\le1$. This proves $`B_*\le R`$ for large $p$.

For the other inequality it suffices to consider $\Delta\le c''_a\log p$, since $`B_*\ge1`$. Take $m=\lceil100\cdot4^k\log p\rceil$. The unit in (2) gives $\log|S_{m+1}|\le (n-1)H+d\log(C(m+1)n)\ll_a\Delta$ by the same native packing argument, including for alphabets larger than $p$. The collision probability of $m$ independent binary copies is at least $1/|S_{m+1}|$, whereas $U<t_k$ contributes at most $t_k^{2m}\le p^{-2}$. Since $|S_{m+1}|\le p$, this gives $`B_*/p\ge(1-1/p)/|S_{m+1}|`$. The additive $O(1/p)$ in the logarithm is absorbed using (3) and $b\ge1$. This proves (5).

Equivalently, the full upper-tail count has the following pointwise arithmetic description:
```math
 \log(p/R)\asymp_a\min\left(\log p,
     \ \inf_{P(x)=0\bmod p}\{n\log M(P)+k\deg P\}\right).
```
The infimum is over monic irreducible algebraic unit polynomials, including cyclotomic ones. For the lower bound use (2) or the saturated alternative. For the upper bound apply the same $m$-copy argument with any such marking polynomial and use $`B_*\le R`$; the trivial frequency gives the cap.

At each prime the number of multipliers with $R\ge p^{1-\epsilon}$ is at most $\exp[(O_a(\epsilon^2)+o(1))n/k]$ when $\epsilon>0$ is fixed sufficiently small and $k=o(n)$ in the stated range. Indeed (2) gives $d\ll_a\epsilon n/k$ and $H\ll_a\epsilon$. At any fixed positive log-measure ceiling $v$ below the log plastic number, the number of normalized integer polynomials of degree $d$ is at most $\exp((v/2+o_d(1))d)$. Take $v=C_a\epsilon$. Summing over the degrees and counting at most $d$ roots per polynomial adds $o(n/k)$ to the log count. [Bounded-measure polynomial count](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#counting-the-polynomials-and-their-marked-roots)
