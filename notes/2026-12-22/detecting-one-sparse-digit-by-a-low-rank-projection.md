# Detecting one sparse digit by a low-rank projection

Let $\alpha$ be a nontorsion algebraic unit with sufficiently small $H=\ln M(\alpha)>0$. Put

~~~math
       L=\ln(1/H),\qquad \kappa=1/48,\qquad T=H^{2-\kappa}.
~~~

At **every** width $n$, take independent Poisson digits $`X_i`$ of common mean $t$, with $0\lt t\le T$. In nats we prove

~~~math
  \boxed{\displaystyle
       \mathsf H\left((X_i)_{i\lt n}\,\middle|\,
                         \sum_{i\lt n} X_i\alpha^i\right)
                         \ll nt H^\kappa L^2 .}                     \tag{1}
~~~

For a fixed number $j$ of independent uniform draws among the first $n$ positions, let $`N_j`$ be their count vector, $`Z_j`$ their sum of powers, and $`I_1`$ their first position. With the notation of [the coefficient bound](what-one-sum-determines-at-the-matching-length.md#from-an-average-to-one-coefficient), we get

~~~math
  \boxed{\begin{aligned}
       E_j&=\mathsf H(N_j\mid Z_j)\ll j H^\kappa L^2,

       \\ D_j&=\mathsf I(I_1;N_j\mid Z_j)\ll H^{\kappa/2}L
                            \qquad(1\le j\le nT/4).
  \end{aligned}}                                                       \tag{2}
~~~

In particular the loss at the matching length on long prime reductions tends to **zero**. The range in (2) extends above that length by a factor of order $H^{-\kappa}$. This gives a stronger sufficient condition for uniform growth, stated below. It does not prove uniform growth.

## A projection separating large coefficients

Use the [contracting projection at multiplicity one](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity). In $`\ell^2(\mathbb N_0)`$ take the real span $V$ of the real and imaginary parts of the sequences of powers of contracting conjugates. Let $\Pi$ project orthogonally onto $V$, and put

~~~math
   a=1-e^{-2H},\qquad u_i=\Pi e_i/\sqrt a,\qquad v_i=\langle u_0,u_i\rangle.
~~~

Thus $`U(\alpha^i)=u_i`$ defines an additive map on $\mathbb Z[\alpha]$, since integer relations vanish at every conjugate. We have $`\|u_0\|=1`$ by the cited projection identity. Let $A$ be the adjoint on $V$ of the restricted left shift. Then $A$ is a contraction and

~~~math
     Au_i=u_{i+1},\qquad a\sum_{i\ge0}u_i u_i^\ast=I,\qquad
     \|w\|^2-\|Aw\|^2=(e^{2H}-1)|\langle u_0,Aw\rangle|^2.             \tag{3}
~~~

Indeed the first two identities follow by taking coordinates and by Parseval. Hence $`AA^\ast=I-a u_0u_0^\ast`$, giving the last identity by evaluating $(AA^\ast)^{-1}$ on $Aw$.

Fix $b=1/100$ and let $`J=\{i\ge0\mid v_i\ge b\}`$. By (3), $`|J|\ll1/H`$. We claim that for every $0\lt\delta\le1$ with $\delta/H$ sufficiently large there is an orthogonal projection $P$ fixing $`u_0`$, of rank $O(\delta^{-4})$, such that for some absolute $c>0$

~~~math
  \boxed{\displaystyle
      \sup_z\#\{i\in J:\|Pu_i-z\|\le c\delta\}\le\delta/H .}         \tag{4}
~~~

To construct $P$, take the span of $`u_0`$ and the eigenvectors of $`\sum_{i\in J}u_i u_i^\ast`$ of eigenvalue at least $c^2\delta^4/H$. The rank bound follows from the trace. Suppose a ball as in (4) contains the projected vectors indexed by a set $S\subseteq J$ of size $m>\delta/H$.

First, at least a constant times $m^2$ ordered pairs $i\lt j$ in $S$ have $`v_{j-i}\ge b^2/2`$. Indeed put $B=(I-A^\astA)^{1/2}$ and use the isometry

~~~math
       (w_0,w_1,\ldots)\mapsto(Aw_0,Bw_0,w_1,\ldots)
~~~

on the Hilbert sum of copies of $V$. Starting from $`(u_0,0,\ldots)`$, its iterates are unit vectors with pairwise inner products $`v_{|i-j|}`$. The sum of the iterates indexed by $S$ has inner product with $`(u_0,0,\ldots)`$ at least $bm$, so the sum of all pairwise inner products is at least $b^2 m^2$. The assertion follows since each term is at most one and $m$ is sufficiently large.

By (3), only $O(1/H)$ positive differences $h$ can have $`v_h\ge b^2/2`$. Discard each such difference occurring in fewer than $`c_1 m^2 H`$ pairs, with $`c_1>0`$ sufficiently small. A constant times $m^2$ pairs remain. Since each difference occurs at most $m$ times, the set $F$ of retained differences satisfies

~~~math
       |F|\gg m,\qquad |S\cap(S-h)|\gg \delta^2/H\quad(h\in F).
~~~

Let $w$ be the average of $`u_i`$ on $S$. On any subset $R\subseteq S$ of size $\gg\delta^2/H$ the average has component perpendicular to $P$ of norm at most $`c\delta^2/\sqrt{H|R|}`$, by the spectral cutoff and Cauchy–Schwarz. Its projected component is within $c\delta$ of the center. Thus the averages on $S\cap(S-h)$ and its translate by $h$ are each within $O(c\delta)$ of $w$, with constants independent of $c$. Since $A^h$ sends the first average to the second,

~~~math
                     \|A^h w-w\|\ll c\delta\qquad(h\in F).
~~~

In particular $`\langle u_0,A^h w\rangle\ge b/2`$ for $c$ small, since $`\langle u_0,w\rangle\ge b`$. With $r=\max F$, telescoping (3) now gives

~~~math
       O(c\delta)\ \ge\ \|w\|^2-\|A^r w\|^2
             \ \ge\ (e^{2H}-1)|F|b^2/4\ \gg\ \delta .
~~~

This is impossible on fixing $c$ sufficiently small, proving (4).

## Overlap with a prescribed shift

For any suffix length $0\le l\lt n$ let $\mu$ be the law of $`\sum_{i=1}^l X_i\alpha^i`$ with independent Poisson digits of mean $t$. Uniformly for nonzero shifts $q$ in the field,

~~~math
        \sum_z\min\{\mu(z),\mu(z-q)\}\ll t\ln(e/t)/H .              \tag{5}
~~~

Here are details to obtain the needed scale without a width restriction. Among the first $n$ powers one can select $\gg nH$ sites on which all binary sums are distinct. To see this, include each position independently with probability $H/10$ and put independent fair bits at the included positions, disclosing their positions. Given the sum and all earlier bits, at an included position subtract the earlier terms, divide by the current power and take the coordinate along $`u_0`$ under $U$. After subtracting the known mean of the later contributions the result is the bit plus centered noise. Its variance averaged over the later inclusions is at most

~~~math
                       \frac{H}{40}\sum_{j\ge1}v_j^2\le1/40
~~~

by (3) for small $H$. Rounding therefore errs with probability at most $1/10$. The chain rule and the binary entropy bound for a decision with this error give mean reading entropy at least a positive constant times the expected number of included sites. Take a realization maximizing reading entropy minus half this constant times the number $s$ of included sites. Its objective is at least its mean $\gg nH$, and at most $s\ln2$. Hence $s\gg nH$ and the log binary support is $\gg s$. The [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) then gives a dissociated set of size $\gg s$.

Take the sum $W$ of independent Poisson digits of mean $t$ on the first $2n$ sites. At each selected position $i$ its law contains an independent summand of law $\alpha^i\mu$ (scaling the random variable). Hence the overlap at shift $\alpha^i q$ is at least the left side of (5) by convolution. Add independent fair bits in these selected directions, one by one. The entropy gained per bit is at most $\ln2$ times one minus this overlap, by separating the common part of the two output laws, as in the [translated windows argument](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#placing-many-translated-windows-in-a-single-sum). Yet the final entropy is at least the entropy of the added bits, by conditioning on $W$ and using distinct sums. Thus the overlap times $\gg nH$ is bounded by $\mathsf H(W)\ll nt\ln(e/t)$, the latter by the geometric entropy bound on each digit. This proves (5).

## Deciding whether the first digit is positive

Use the parameters

~~~math
       y=H^{1/24},\qquad \delta=H^{1/8},\qquad
       \lambda=t/T\in(0,1].
~~~

In the suffix experiment let $`Y=\sum_{i=1}^l X_i\alpha^i`$ and let $`\mu_j`$ be the law of $Y+\alpha^j$, so $`\mu_0`$ is the law of $Y+1$. The following event $G$ is a test on an observed sum $z$. Use $P$ from (4) and require

~~~math
             \|PU(z)-\mathbb E PU(Y)-u_0\|\le c\delta/3.
~~~

By independence and (3),

~~~math
 \begin{aligned}
     \mu_0(G^c)&\le \epsilon,
      &\epsilon&=\Pr\{\|PU(Y)-\mathbb E PU(Y)\|>c\delta/3\}
         \ll\frac{t\,\mathrm{rank}(P)}{H\delta^2}
         \ll \lambda H^{11/48}.
 \end{aligned}                                                       \tag{6}
~~~

We bound the overlap of the two unnormalized laws $\mu$ and $`t\mu_0`$. Up to the common factor $e^{-t}$, this is the minimum error mass in deciding between first digits zero and one. There are two parts to $\mu$.

**A site with coefficient close to one.** Call a site $1\le i\le l$ close if $`v_i>1-y`$. There are $O(y/H)$ such sites. Indeed at each such index $`\|u_i\|^2\ge(1-y)^2`$ and the drop from the preceding squared norm is $\gg H$ by (3). The subprobability of $Y$ on which at least one close site is occupied is bounded pointwise by $`t\sum_{i\ {\rm close}}\mu_i`$. This follows by weighting by the number of occurrences, since $`k\Pr(X_i=k)=t\Pr(X_i=k-1)`$. By subadditivity of the minimum and (5), its overlap with $`t\mu_0`$ is at most

~~~math
       Ct\,\frac{y}{H}\frac{t\ln(e/t)}{H}
              \ll t\sqrt{\lambda}\, H^\kappa L .                     \tag{7}
~~~

The shift $\alpha^i-1$ is always nonzero. Here $y=H^{2\kappa}$ and $\lambda\ln(e/t)\ll\sqrt\lambda L$.

**No close site occupied.** We show that

~~~math
             \Pr(Y\in G,\ \text{no close site occupied})
                      \ll t\lambda H^\kappa.                         \tag{8}
~~~

For the needed scalar deviation bound put $`R=\sum_{i=1}^l v_i(X_i-t)`$. For $z=1$ or $z=y$,

~~~math
      \Pr\{R\ge z/2,\ X_i=0\text{ whenever }v_i>z/100\}
                      \ll t^3 .                                     \tag{9}
~~~

To prove this, drop the nonpositive contributions on the indicated zero sites. For the remaining centered sum the variance is at most $t/a$ and each coefficient is at most $b'=z/100$. For every $s>0$ the log exponential moment is at most $(t/a)(e^{sb'}-1-sb')/(b')^2$. This follows from the Poisson formula and the increasing function $`(e^u-1-u)/u^2=\int_0^1(1-r)e^{ru}\,dr`$, also for negative coefficients. Take $s=\ln(1/t)/(4b')$. The log bound is $O(t^{3/4}/(Hy^2))=o(1)$, so the probability is at most $O(t^{100/8})$.

Passing $G$ forces $R\ge1-c\delta/3$ since $`Pu_0=u_0`$. Except for probability $O(t^3)$ there must be an occupied site $j$ with $`v_j>1/100`$, by (9). If no close site is occupied then $`v_j\le1-y`$. Remove one occurrence at $j$. The remaining sum, still centered by the original mean, has scalar component at least $y/2$. Hence we may require a second occurrence at some $k$ with $`v_k>y/100`$, allowing $k=j$. The probability lost in doing so is at most $O((t/H)t^3)$ by summing the one-occurrence identity over $j\in J$ and applying (9) to the remaining law.

There are $O(1/(Hy^2))$ possible $k$ by (3). Weight the event by the number of these ordered pairs of occurrences. For each pair of sites this leaves $t^2$ times the original independent law for the remaining digits, by the same Poisson identity twice. For $j=k$ the weight uses $`X_j(X_j-1)`$. If the remaining centered projected vector has norm at most $c\delta/3$, passing $G$ requires

~~~math
                   \|Pu_j-(u_0-Pu_k)\|\le 2c\delta/3 .
~~~

For each $k$ this leaves at most $\delta/H$ choices of $j$ by (4). On the exceptional event of probability $\epsilon$ use all $O(1/H)$ choices. Thus the total is bounded by

~~~math
    O\left(t^3(1+t/H)+
        \frac{t^2}{H^2 y^2}(\delta+\epsilon)\right)
                      \ll t\lambda H^\kappa ,
~~~

because $\epsilon\ll\delta$ and $T\delta/(H^2y^2)=H^\kappa$. This proves (8).

## Entropy and fixed counts

Outside $G$ use (6) to charge $t\epsilon$ to the overlap. Inside $G$ use (7) and (8). Thus

~~~math
       \sum_z\min\{\mu(z),t\mu_0(z)\}
                 \ll t\sqrt{\lambda}\,H^\kappa L .                  \tag{10}
~~~

For an independent first Poisson digit $`X_0`$ decide whether $`X_0>0`$ from $`X_0+Y`$ by comparing the two masses in (10). For digits zero and one the error is precisely $e^{-t}$ times that overlap. Larger digits contribute at most $O(t^2)$. The binary entropy of this error probability is $O(tH^\kappa L^2)$, since $\sqrt\lambda\ln(1/\lambda)$ is bounded. Given the indicator of positivity, the remaining digit entropy is $O(t^2\ln(e/t))$ by the geometric entropy bound applied to $`X_0-1`$ conditional on positivity, of mean $O(t)$. Consequently

~~~math
                  \mathsf H(X_0\mid X_0+Y)\ll tH^\kappa L^2 .
~~~

Condition successively on earlier digits, subtract their contributions and divide by the current power. This reduces each term of the entropy chain rule to the same suffix estimate and proves (1).

Given the total number $K$ of Poisson draws, the counts have the fixed-count law. Further conditioning on $K$ in (1) gives $`\mathbb E E_K\ll ntH^\kappa L^2`$. By the [coefficient identity and inequality (8)](what-one-sum-determines-at-the-matching-length.md#from-an-average-to-one-coefficient), the sequence $`E_j`$ is nondecreasing and

~~~math
                  D_j\le E_{j+h}/(h+1)+\ln(1+h/j).
~~~

Take $t=4j/n\le T$. Then $\Pr(K\ge 2j)$ is bounded below by an absolute positive constant, for instance by the second moment inequality. Thus $`E_{2j}\ll jH^\kappa L^2`$. Taking $h=\lfloor jH^{\kappa/2}L\rfloor$ proves (2), including when $h=0$.

## A sufficient inequality on the prime cycle

At an $n$-bit prime $p$ take a multiplier $x$ of order at least $n$. Let $\Sigma$ be the set of all subset sums of $1,x,\ldots,x^{n-1}$, put $`S=\log_2|\Sigma|`$ and $k=1+\lceil S^2/n\rceil$. Uniform growth means $S\gg n$ over all these inputs. On the [long reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) available under failure of uniform growth, $S\sim nH/\ln2$ and $nH^2\to\infty$. For any fixed count $j$ with $1\le j\le nT/4$ the fibers agree with those at the unit. Indeed the absolute norm of a nonzero difference there is bounded by $e^{nH}(2n)^d\lt p$ for degree $d$ on these reductions. Thus (2) holds unchanged even though the auxiliary Poisson experiment uses unbounded counts only at the unit.

In particular, uniformly in this range,

~~~math
       \mathsf H(I_1\mid Z_j)=
           \ln j-\mathbb E\ln(1+\mathrm{Bin}(j-1,1/n))+D_j
                        =\ln j+O(H^{1/96}L).
~~~

At $k$ the first-position information is therefore $2\ln(n/S)+o(1)$. In particular the estimate

~~~math
                  D_k+S/n\gg (S/n)^{1/100}
~~~

at all sufficiently large eligible inputs would imply uniform growth, since $1/96>1/100$. Uniform growth implies this estimate immediately.

There is a second formulation close to the [earlier disjoint replacement test (11)](what-one-sum-determines-at-the-matching-length.md#a-sufficient-count-with-no-probabilities-on-the-alternatives). Given $`Z_j`$, draw two independent count vectors $N,N'$ with the conditional law of $`N_j`$. This amounts to drawing one uniform ordered word and resampling uniformly among ordered words with the same sum. Define the expected fraction of occurrences changed by

~~~math
                   R_j=\frac{\mathbb E\|N-N'\|_1}{2j}.
~~~

For every input, $`R_j\le\sqrt{2D_j}`$. Indeed given $N$ the law of the first index is $N/j$, and $`D_j`$ is the mean divergence of this law from the one given only $`Z_j`$. Apply Pinsker's inequality, Jensen and the triangle inequality. Thus on the long reductions $`R_j=o(1)`$ uniformly up to $nT/4$. This controls the mass of alternatives even at larger widths than in the disjoint replacement test. A single disjoint replacement can still have very little conditional mass.

The following assertion is **equivalent** to uniform exponential growth. For an absolute $C>0$, at every sufficiently large $n$-bit prime and every multiplier of order at least $n$, require

~~~math
     \boxed{\displaystyle
             R_j\ge 1/100,\qquad
             j=\min\left\{n,\left\lceil Cn(S/n)^{2-1/50}\right\rceil\right\}.}
                                                                       \tag{11}
~~~

Again it suffices to test orders above $p^{1/3}$. Indeed on the long reductions $j=o(nT)$ as $1/50\lt\kappa$, contradicting (11). Conversely if $S\gg n$ then $C$ can be chosen so $j=n$. At this count

~~~math
      E_n\ge n\ln n-\ln(n!)-\ln p\ge (1-\ln2-o(1))n ,
~~~

because given the vector there are at most $n!$ ordered words and the sum takes at most $p$ values. But $`E_n=\mathsf H(N\mid N',Z_n)\le\mathsf H(N-N')`$. The latter is at most

~~~math
        n\left((1+m)\ln(1+m)-m\ln m+m\ln 2\right),\qquad m=2R_n,
~~~

by the geometric entropy bound on magnitudes, concavity and at most one sign bit per nonzero coordinate. For $m\le1/50$ this is less than $0.12n$, proving the required lower bound at $n$. The open step is to force the loss at the much smaller count in (11) when $S/n$ is small.
