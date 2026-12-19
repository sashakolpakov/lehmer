# First-size tests on every large subset of a sparse mask

Let $p$ be odd, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Write $g_i=x^i$ on $F=[0,n)\cap\mathbb Z$ and

~~~math
 M=\ln\#\left\{\sum_{i\in I}g_i:I\subseteq F\right\},\qquad
 a=M/n,\qquad L=\ln(1/a).
~~~

Assume $a\to0$ and $a\le5H_n/4$ where $H_n$ is the minimum positive log Mahler measure of a unit of degree at most $n$. One can equally use the [exact reductions with log measure asymptotic to the ordinary rate](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#how-this-applies-without-a-degree-comparison). The argument does not require a small critical moment.

## What survives sampling and arbitrary further deletions

Choose any fixed $\beta,\ell,\rho>0$ satisfying

~~~math
       8\beta+4\ell+3\rho<1,\qquad
       B=\lfloor(aL)^{-\beta}\rfloor,\quad
       \Lambda=(aL)^{-\ell},\quad U=(aL)^{-\rho},\quad
       T=\lfloor\exp(U/2)\rfloor .
~~~

Choose a uniform random subset $E$ of $\lfloor\Lambda M\rfloor$ sites. With probability tending to one we can delete $o(|E|)$ sites to get a set $D$ with both properties below.

1. There is **no** nonzero vanishing word on $D$ of weight at most $T$ with integer coefficients of absolute value at most $B$. Weight counts nonzero sites. In particular all words with at most $T/2$ terms and coefficients of absolute value at most $B/2$ have distinct readings.
2. Fix $\lambda_0>1/\ln2$. For **every** subset $A\subseteq D$ of size $m=\lambda M$ with $\lambda\ge\lambda_0$, there are two first sizes $k\le K$ satisfying

~~~math
          T/2\lt k\le K\le
             \left(\lambda(1-e^{-1/\lambda})+o(1)\right)M,
                   \qquad K>T .                                     \tag{1}
~~~

At size $K$ the primitive signed returns in $A$ have at least

~~~math
                \frac12\left(\frac{2-o(1)}{e^{1/\lambda}-1}\right)^K
~~~

distinct supports. At size $k$ there is a **single target**, possibly nonzero, with a uniform family of signed representations satisfying the simultaneous tests below. All the errors are uniform even when $A$ is chosen after the deletions. The sampling and deletion conclusion also holds if $\Lambda$ is replaced throughout by any fixed constant greater than $\lambda_0$.

The sizes concern the original binary sums or differences of two binary sums on $A$. There is no need to impose local uniqueness tests on the successful words. The earlier [test using uniqueness inside short blocks](the-first-size-of-a-local-binary-collision-forces-primitive-returns.md) worked on the much longer list before sampling.

## Prescribing signed sites and an arbitrary split of the rest

A signed representation of $y$ is a word $P$ of digits $0,1,-1$ with $\sum_i P_i g_i=y$. We call it irreducible here if it is nonempty and no nonempty **proper** subsum with the given signs vanishes. At $y=0$ these are the primitive returns. For other targets even the whole sum is nonzero. Write $R_s(y)$ for the number of such representations of weight $s$ on $A$. Put

~~~math
 \tau=M^{-1/4},\quad z=\frac{e^{(1+\tau)/\lambda}-1}{2},\qquad
 f(s)=\frac{s}{2\ln(\mathrm e+s)},\qquad h(s)=e^{-f(s)} .
~~~

The two sizes in (1) are

~~~math
      k=\min\{s\ge1:\ \max_y R_s(y) z^s\ge h(s)\},\qquad
      K=\min\{s\ge1:\ R_s(0)z^s\ge h(s)\}.                           \tag{2}
~~~

Choose a maximizing target at $k$ and take $P$ uniform over **all** its irreducible representations at that size. Let $C$ prescribe signs at $b$ specified sites. Then

~~~math
                 \Pr\{C\subset P\}\le q^b,\qquad
                q=z\exp(f(k)/k)=(1+o(1))z.                          \tag{3}
~~~

For any integer $r\ge2$, integer $t\ge1$, and $r$ prescribed readings $y_1,\ldots,y_r$, the same law satisfies

~~~math
 \boxed{\displaystyle
 \Pr\left\{\begin{array}{l}
  C\subset P,\ \ P\setminus C=P_1\sqcup\cdots\sqcup P_r,
  \\ |P_j|\ge t,\quad\sum_i (P_j)_i g_i=y_j\quad(1\le j\le r)
            \quad\text{for some such split}
 \end{array}\right\}
 \ \le\ q^b \exp\!\left(-\frac{c(r-1)t}{\ln^2(\mathrm e+t)}\right) .}   \tag{4}
~~~

Here $c>0$ depends only on $\lambda_0$. The sizes and the sites of the pieces may all be chosen after seeing $P$. In particular the estimate does not pay for the number of possible set partitions. It bounds the chance of even one successful partition. For $b=0$ and two pieces it controls the event that a designated field element occurs anywhere among the subsums with both sides of size at least $t$.

The result is also a cover obstruction. If one gives nonnegative weights to tests as in (3) and (4) so that each representation under this law has total covering weight at least one, the sum of the weights times their respective right hand sides must be at least one. This follows by integrating against the same probability law. Unlike [the block reading cover](a-cover-bound-for-primitive-returns-after-prescriptions-and-erasures.md), these tests may split across the whole list without fixed blocks. Here the target at $k$ is unrestricted.

## Proof after the sparse set is available

This part applies to any list of $m$ sites in an odd prime cycle with at most $e^M$ subset sums and no relation as in property 1 for coefficients through two. Write $Z(v)$ for the sum of $v^{|P|}$ on all signed returns, including the empty word. For $0<v\le1/2$ it satisfies

~~~math
     Z(v)\ge(1+2v)^m e^{-M},\qquad
     \frac{vZ'(v)}{Z(v)}\le\frac{2v}{1+2v}m .                         \tag{5}
~~~

Indeed $Z(v)/(1+2v)^m$ is the collision probability for independent binary sums of bit bias $u$ satisfying $u(1-u)=v/(1+2v)$, by comparing the probabilities of differences at one site. This proves the first assertion by Cauchy–Schwarz. For the second, at any one site the contribution to $Z(v)$ from choosing a fixed sign is at most $v$ times the contribution from omitting that site. The partition on the other sites has its maximum at target zero by Fourier inversion with nonnegative factors $1+2v\cos\theta$. Thus the probability of occupancy under weights proportional to $v^{|P|}$ is at most $2v/(1+2v)$. Sum over the sites.

We have $M\to\infty$ already by distinctness of the $n$ individual powers. Since $\lambda\ge\lambda_0>1/\ln2$, eventually $ze^\tau<1/2$ uniformly. At $v=z$ we have $\ln Z(z)\ge\tau M$. Under the corresponding law the weight $S$ satisfies

~~~math
 \mathbb E e^{\tau S}
       =\frac{Z(ze^\tau)}{Z(z)}
       \le\left(\frac{1+2ze^\tau}{1+2z}\right)^m
       \le\exp\big(\mu(\tau+\tau^2)\big),\qquad
 \mu=\frac{2z}{1+2z}m\le(1+\tau)M .
~~~

The first upper bound integrates the second part of (5). Thus $\Pr(S>\mu+4\tau M)\le e^{-2\tau^2 M}$ for large $M$. In particular the part of $Z(z)$ through weight $W=\lfloor\mu+4\tau M\rfloor$ tends to infinity.

If $K$ in (2) did not exist through $W$, the total activity of primitive returns through this weight would be at most $\sum_{s>T} h(s)=o(1)$ by property 1. Every return is a disjoint union of primitive ones, by repeatedly removing a minimal nonempty vanishing part. Counting arbitrary ordered lists of these pieces bounds the truncated partition by a geometric series of sum $1+o(1)$, a contradiction. Hence $K$ exists, and $k\le K$. Since $\mu/M=\lambda(1-e^{-(1+\tau)/\lambda})=\lambda(1-e^{-1/\lambda})+O(\tau)$, the upper bound in (1) follows. For $s\le T/2$ two different representations of one target would give a forbidden relation by subtraction. A single one cannot meet the threshold since $z^s\le2^{-s}<h(s)$. This proves (1). A primitive return on a given support allows only itself and its opposite as returning signings there. Any other signing would flip a nonempty proper subset whose sum vanishes, using invertibility of two. The support count follows from (2), since $h(K)^{1/K}\to1$ and $2z=(1+O_{\lambda_0}(\tau))(e^{1/\lambda}-1)$.

A nonempty restriction of any irreducible representation is itself irreducible. For $0<b<k$ the number left after fixing $C$ is therefore bounded by $z^{-(k-b)}h(k-b)$ by (2), since the remainder has a fixed target. Divide by $R_k(y)\ge z^{-k}h(k)$ at the selected target $y$. For $b=k$ the same bound holds using $h(0)=1$. The inequality

~~~math
       h(k-b)/h(k)\le\exp(b f(k)/k)
~~~

follows because $f(s)/s$ decreases, proving (3).

For integers $1\le j\le l$,

~~~math
 f(j)+f(l)-f(j+l)
     \ge \frac j2\left(\frac1{\ln(\mathrm e+j)}
                       -\frac1{\ln(\mathrm e+2j)}\right)
     \ge \frac{c_1 j}{\ln^2(\mathrm e+j)}
~~~

for some absolute $c_1>0$, again using decreasing $f(s)/s$. Hence

~~~math
     \sum_{j=t}^{v-t} h(j)h(v-j)
          \le h(v)\exp\!\left(-\frac{ct}{\ln^2(\mathrm e+t)}\right)
                      \quad(v\ge2t)
~~~

for sufficiently large $t$. Indeed sum twice over the smaller index, splitting its exponential penalty in half and using eventual monotonicity and summability.

Define $t_0=\lfloor T/2\rfloor$. We will prove (4) for **every** $t\ge1$. For $t\ge t_0$ the convolution argument already works since all the indices are large. For $t<t_0$ use uniqueness through $t_0$ from property 1 to avoid a large constant per small piece.

More explicitly, the convolution bound above has a factor at most $\exp(-c_3 t/\ln^2(\mathrm e+t))$ for some absolute $c_3>0$ and all sufficiently large $t$. Put

~~~math
     \alpha_t=\exp(-ct/\ln^2(\mathrm e+t)),\quad
     \zeta=z\exp(f(t_0)/t_0),\quad
     \epsilon_0=\exp(-c_3 t_0/\ln^2(\mathrm e+t_0)).
~~~

Here $c>0$ may depend on $\lambda_0$. Choose it small enough that $c<c_3$ and uniformly for $1\le t\le t_0$,

~~~math
              2\zeta^t+\epsilon_0\le\alpha_t,\qquad
              (z e^{1/2})^t\le\alpha_t.
~~~

Indeed $2\zeta$ stays a fixed distance below one by $\lambda\ge\lambda_0$, and $z e^{1/2}\le e^{1/2}/2<1$. Thus $2\zeta^t\le (2\zeta)^t\le(1-c_4)\alpha_t$ for some $c_4>0$ by decreasing $c$. Also $\epsilon_0=o(\alpha_t)$ uniformly since $s/\ln^2(\mathrm e+s)$ is eventually increasing.

For any $v\le k$ let $C_r(v)$ count irreducible words of size $v$ admitting the prescribed split into $r$ pieces, each of size at least $t$. The list of targets is suppressed in the notation. We claim that

~~~math
                  z^v C_r(v)\le h(v)\alpha_t^{r-1}
                 \qquad(v\lt k\ \text{or}\ r\ge2).
~~~

For $r=1$ this is (2). For $v\le t_0$ the entire word is unique if it exists, since it has a specified reading equal to the sum of the prescribed readings. In that case $v\ge rt$, and $z^v/h(v)\le (ze^{1/2})^v\le\alpha_t^r$. Otherwise $v>t_0$. Induct on $r$, counting by the size $j$ of the first piece. The remainder is itself irreducible. Each size gives at most the product of the number of possibilities for the first piece and the corresponding $C_{r-1}(v-j)$ for the remaining targets.

* If both sizes exceed $t_0$, the induction estimate, (2) and the convolution bound give in total at most $h(v)\alpha_t^{r-2}$ times $\exp(-c_3 s/\ln^2(\mathrm e+s))$, where $s=\max(t,t_0)$. This proves the claim for $t>t_0$. Otherwise the last factor is $\epsilon_0$.
* If $j\le t_0$, there is only one possible first piece across **all** such sizes by uniqueness at its reading. By induction the contribution is at most $z^j h(v-j)\alpha_t^{r-2}\le h(v)\zeta^t\alpha_t^{r-2}$.
* If $v-j\le t_0$, there is only one possible remainder across those sizes. The contribution is at most $z^{v-j}h(j)\le h(v)\zeta^{(r-1)t}\le h(v)\zeta^t\alpha_t^{r-2}$. Here $v-j\ge(r-1)t$ and $\zeta^t\le\alpha_t$.

The small-piece estimates use $h(v-u)/h(v)\le\exp(u f(v)/v)$ and $v>t_0$. The three bounds sum to at most $h(v)\alpha_t^{r-1}$, as claimed. Finally use $v=k-b$. When a prescribed $C$ is present, the remainder is an irreducible word counted by $C_r(k-b)$. Divide by $R_k(y)$ and use the same ratio as in (3), obtaining (4).

### An extra gain for small pieces

When $\lambda\to\infty$, for $1\le t=o(T/(\ln^2 T\cdot\ln(2\lambda)))$ one can replace the exponential factor in (4) by

~~~math
                         \left(3(ze^{1/2})^t\right)^{r-1}.
~~~

Indeed use $\alpha_t=3(ze^{1/2})^t<1$ for these $t$. Then $2\zeta^t\le 2\alpha_t/3$ and $\epsilon_0=o(\alpha_t)$ since $|\ln z|=O(\ln(2\lambda))$. The induction at this fixed $t<t_0$ goes through unchanged. Thus each additional piece in this range incurs an exponent of order $t\ln\lambda$ even when its sites are not specified beforehand.

## Obtaining the sparse set

Write $Y_J(x)$ for the number of subset sums on an interval $J$. We use the [unit and short interval estimates](primitive-returns-beyond-an-exponential-weight-cutoff.md#locating-the-first-crossing). They give an algebraic unit $\alpha$ of degree $d$ reducing to $x$, with log measure $H$ satisfying

~~~math
  4a/5\le H\le(1+o(1))a,\qquad
  d\ll n a^{4/3}/L,\qquad
  \ln Y_J(x)\ge\ln Y_J(\alpha)-o(a)|J|
~~~

uniformly in the interval. In the exact reductions one can take $H\sim a$ and equality of the counts, with the same degree bound.

Choose $2\beta+\ell<\kappa<(1-3\rho)/4$ and put

~~~math
       R=(aL)^{-\kappa},\qquad
       w=\left\lfloor c_2 d (Ra)^{-4/3}L^{-1/3}\right\rfloor,\qquad
       g=\lceil d U/a\rceil .
~~~

We have $w/d\to\infty$, $w=o(n)$ and $g=o(w)$ since $3\rho+4\kappa<1$. Every interval $J$ of length $j\le w$ contains a set of at least $Raj$ sites with all binary subset sums distinct. To check the dependence on the growing $R$, the [fourth-root estimate](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
   \frac1w\ln Y_{[0,w)}(\alpha)
                 \gg \left(\frac{\ln(w/d)}{w/d}\right)^{3/4}
                 \gg_\kappa c_2^{-3/4} RaL,
~~~

since $\ln(w/d)\sim4(1-\kappa)L/3$. Take $c_2$ small enough to have $\ln Y_{[0,w)}(x)>4RawL$. Splitting this interval into at most $2w/j$ shorter ones and translating gives $\ln Y_J(x)>2RajL$. The [binary Sauer inequality and translated dissociated estimate](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) give the claimed set, since a maximum size below $Raj$ would give $\ln Y_J(x)\le Raj\ln(\mathrm e/(Ra))\le2RajL$.

Divide $F$ into $\lceil n/w\rceil$ consecutive intervals of nearly equal lengths and discard the last $g$ sites of each, leaving blocks $J$. The discarded fraction is $o(1)$, so by expectation the random sample loses only $o(|E|)$ sites to these gaps with probability tending to one.

Let $Z_{J,B}(v)$ count all words on $J$ with integer coefficients of magnitude at most $B$ and zero reading, at weight $v$ per nonzero site. For $Bv\le1/2$ its Fourier factor at phase $\theta$ is $1+2v\sum_{b=1}^B\cos(b\theta)$, which is nonnegative. Bound it by the exponential of its linear part and apply Hölder to the resulting $B$ exponential factors over frequencies. This gives

~~~math
      Z_{J,B}(v)
       \le \mathbb E_\xi \exp\left(2Bv\sum_{i\in J}
                        \cos(2\pi \xi g_i/p)\right)
       \le \exp\left(4j^2(Bv)^2/(Raj)\right).                         \tag{6}
~~~

Here $\xi$ is uniform in $\mathbb F_p$. The first inequality in (6) uses the fact that multiplication by $b$ preserves its law for $1\le b\le B<p$. For the second, the same translated dissociated estimate applies to exponential factors directly. Intersect $J$ with each translate of a dissociated set of size $b_0\ge Raj$ in $J$, using the $2j-1$ possible shifts. Each site occurs $b_0$ times. Apply Hölder to the translated sets with equal exponents $2j-1$. On each such set use $e^{t\cos\theta}\le\cosh t+\sinh(t)\cos\theta$ with $t=2Bv(2j-1)/b_0$. All nonconstant terms integrate to zero by dissociation. The bound $\ln\cosh t\le t^2/2$ and total set length $jb_0$ give (6).

Take $v=\mathrm e\Lambda a$, so $Bv=o(1)$ and

~~~math
          \sum_J\ln Z_{J,B}(v)
                  \ll B^2\Lambda^2 M/R=o(|E|).
~~~

A fixed set of $s$ sites lies in $E$ with probability at most $(\Lambda a)^s$. Consequently, for any $t>0$ the probability that $E$ contains a word of weight at least $t$ returning separately on every retained block, with coefficients bounded by $B$ and zero in all gaps, is at most

~~~math
                   e^{-t}\prod_J Z_{J,B}(v).
~~~

Choose $t=\sqrt{|E|(1+\sum_J\ln Z_{J,B}(v))}=o(|E|)$ so this bound tends to zero. In the retained part of $E$ take a maximal collection of disjoint supports of nonempty such relations internal to single blocks. Their union is the support of one word returning separately on the blocks. Thus, with probability tending to one, deleting fewer than $t$ additional sites removes every such internal relation. Call the resulting set $D$.

Finally, suppose a word $Q$ of positive weight at most $T$, supported in $D$, with coefficients bounded by $B$ has zero reading. The [norm argument at a gap](primitive-returns-beyond-an-exponential-weight-cutoff.md#keeping-almost-all-sites-and-requiring-a-large-gap) applies to these coefficients. Indeed $d\ln(BT)+nH=o(n)$ by the degree bound, so reduction modulo $p$ forces $Q(\alpha)=0$. The word must occupy at least two blocks. Split after the first occupied block, writing $Q=A_0+X^b A_1$ with $\deg A_0\le b-g$ and $b$ the first subsequent occupied site. Then $A_0(x)\ne0$ by construction, so $A_1(\alpha)\ne0$. Its absolute value at each contracting or unit-modulus conjugate is at most $BT$, and at an expanding conjugate $\gamma$ at most $BT|\gamma|^{-g}$ by the equation. Its absolute norm is therefore at most

~~~math
                  (BT)^d e^{-gH}<1,
~~~

since $\ln(BT)\le U/2+o(U)$ and $gH/d\ge4U/5$. This contradicts integrality and proves property 1.

Property 2 forces the full collection of tests even after adaptive deletions leaving only slightly more than $M/\ln2$ positions. The number $M/\ln2$ is the first size where the elementary support cap alone forces a collision on every larger list. We still have no upper bound excluding the simultaneous tests (3) and (4) on such a list, and no positive absolute lower bound on $a$.
