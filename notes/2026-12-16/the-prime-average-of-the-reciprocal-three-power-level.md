# The prime average of the reciprocal three-power level

Let $P$ be the minimal polynomial of a fixed nontorsion algebraic unit $\alpha$ with $0<H=\ln M(P)<(\ln2)/3$. For each odd rational prime $p$ and each root $x$ of $P$ in $\mathbb F_p$, let $J_3(p,x)$ be the first power of three at which the support of the ordinary binary subset sums on $1,x,\ldots,x^{j-1}$ has odd size. It is the least modular level matching the three-power coefficients of the parity Lambert series. Give each such root weight $1/p$ and put
~~~math
 B_P(X)=\sum_{2<p\le X}\frac{\#\{x:P(x)=0\bmod p\}}p,\qquad
 A_P(X)=\frac1{B_P(X)}\sum_{2<p\le X}\frac1p
                  \sum_{P(x)=0\bmod p}\frac{\ln p}{J_3(p,x)}.
~~~
Then $B_P(X)\sim\ln\ln X$. With $c_3=2/(3\ln3)$ one has
~~~math
 c_3\,\frac{I(2H)}{2H}\, H
       \ \le\ \liminf_{X\to\infty}A_P(X)
       \ \le\ \limsup_{X\to\infty}A_P(X)\ \le\ c_3 H,                \tag{1}
~~~
where $I(s)=v\operatorname{arctanh}(v)-s$ and $v=\sqrt{1-e^{-2s}}$. The factor $I(2H)/(2H)$ exceeds $16/25$ throughout the range. Using the Gaussian collision bound in the same two-strip argument improves this universal factor to $0.9135$. [Gaussian estimate and constant](the-abel-harmonics-of-the-prime-average-of-modular-levels.md#a-bound-on-the-discrepancy-in-all-signatures) At small $H$ the factor on the left can be improved to $1-Ce^{-c/H}$. For every fixed Salem number in this range the exact limit is $c_3H$.

Consequently **a positive lower bound independent of $P$ for $\limsup_X A_P(X)$ is equivalent to a positive Mahler gap**. The same is true with liminf. This average permits exceptional primes and exceptional roots. The limiting estimates are for each fixed polynomial, with no uniform onset in its degree. [Exact level of the section](the-least-modular-level-detected-by-the-parity-of-ordinary-binary-supports.md#the-exact-section-from-the-support-counts)

## The two rounded widths

Write $C_3(t)=3^{\lceil\log_3t\rceil}$ for $t>0$. Since no native sign word of power-of-three length can vanish at $\alpha$, the signed-return norm bound gives $\ln p\le jH+d\ln j$ whenever $j=J_3(p,x)$. For each fixed $0<\delta<1$ and all sufficiently large primes this gives
~~~math
                   J_3(p,x)\ge C_3((1-\delta)\ln p/H).                \tag{2}
~~~
Indeed any smaller power has $j<(1-\delta)\ln p/H$ and $d\ln j=o_P(\ln p)$. Reflection of the binary support identifies odd size with the existence of a signed zero in the field. [Native nonvanishing and norm bounds](large-prime-factors-of-signed-words-at-their-first-three-power-return.md#the-norm-and-the-first-return)

Write $L=I(2H)/2$. At small $H$ one may take $L=H(1-Ce^{-c/H})$ instead. For a fixed Salem number take $L=H$, using uniform distinct values on the even and odd sites. For each $0<b<L/H$ the reverse bound holds away from a set of rational primes with finite reciprocal sum:
~~~math
                       J_3(p,x)\le C_3(\ln p/(bH)).                    \tag{3}
~~~
In fact choose $b<b'<L/H$ sufficiently close to $L/H$ that $1-b'<L/H$. On a dyad $Y\le p<2Y$ take $t=\lceil\ln(2Y)/(b'H)\rceil$. Apply the strip large sieve to the ordinary width-$t$ word, with the relevant strip law. The law on binary digits differs from that on signs by an invertible affine map modulo each odd prime. The proof of the sieve bound works at every integer width and bounds the **supremum over target residues** by the same sum of absolute nontrivial Fourier coefficients. In particular the sum over degree-one prime ideals, on this dyad, of the largest error from point mass $1/p$ is at most
~~~math
          O_P\big((Y+t^{O_P(1)}e^{Ht}/Y)e^{-Lt+O_P(1)}\big)
                         =O_{P,b'}(Y^{-c(P,b')})
~~~
for some $c(P,b')>0$. Each prime admitting a missing residue at even one root contributes at least $1/p$. Summing the geometric upper bound over dyads proves finiteness of the reciprocal sum of the exceptional primes. On every remaining dyad the full support at those roots persists at every width at least $t$. For large $Y$, $t\le\ln p/(bH)$ throughout the dyad. This proves (3). [Two-strip and high-moment bounds](large-prime-factors-of-signed-words-at-their-first-three-power-return.md#averaging-over-all-degree-one-prime-ideals) · [The Salem sampling bound](the-ranked-prime-factors-of-an-ordinary-signed-word.md#two-ways-to-obtain-the-required-collision-estimate)

One can take both rounding endpoints exactly after deleting one set of primes of finite reciprocal sum:
~~~math
                     C_3((\ln p)/H)\le J_3(p,x)\le C_3((\ln p)/L).
~~~
For the lower bound the possible errors have $jH<\ln p\le jH+d\ln j$ at $j=3^k$. For the upper bound choose $t=\lceil(\ln(2Y)+3\ln\ln(2Y))/L\rceil$ in the same dyadic sieve. Its $Y$ term is $O_P((\ln Y)^{-3})$ and its volume term decays by a power of $Y$ since $H<2L$. Both are summable over dyads. Replacing the resulting $t$ by the rounded power at $(\ln p)/L$ costs only windows $|\ln p-jL|=O_P(\ln(2j))$ at $j=3^k$. Each of the endpoint windows has reciprocal prime mass $O_P(\ln(2j)/j)$, by summing the prime counting upper bound over ordinary dyads. Their union therefore has finite reciprocal sum. With $L/H>0.9135$ from the Gaussian estimate, at a lower harmonic proportion of roots at least $1-\log_3(H/L)>0.917$ the two rounded endpoints coincide. This proportion follows from the phase calculation below. At all remaining roots off the exceptional set the endpoints differ by a single factor of three.

## Averaging the rounding

For each fixed $u>0$, the fractional parts of $\log_3(u\ln p)$ become uniform on $[0,1]$ under the normalized root weights defining $B_P$. Outside the index and ramified primes the roots correspond exactly to degree-one prime ideals. In a complete period between $m+s$ and $m+t$, $0\le s<t\le1$, their reciprocal mass is $(t-s)\ln3+o_P(1)$ by the number-field Mertens theorem at the two endpoints. Higher-degree prime ideals have a convergent reciprocal sum. Summing complete periods and allowing one partial period proves the assertion and the stated asymptotic for $B_P$. Since $v/C_3(v)=3^{\{\log_3 v\}-1}$ off its jump points,
~~~math
 \lim_{X\to\infty}\frac1{B_P(X)}
       \sum_{2<p\le X}\sum_{P(x)=0\bmod p}\frac1p
                 \frac{u\ln p}{C_3(u\ln p)}
           =\int_0^1 3^{z-1}\,dz=c_3 .
~~~
Apply this to (2) and (3). The reciprocal-weight exceptions in (3) have vanishing normalized mass. The upper bound is $c_3H/(1-\delta)$ and the lower bound is $c_3 bH$. Taking the endpoints proves (1). In the Salem case the two rounded bounds also show that $\ln p/(HJ_3(p,x))$ has limiting distribution $3^{U-1}$ for $U$ uniform on $[0,1]$: apply the bounds to each tail probability and use continuity at every positive threshold as $b\uparrow1$, $\delta\downarrow0$. [Mertens' theorem for prime ideals](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/explicit-mertens-theorems-for-number-fields/969F21CD6A8BA66944D9CF1A99A8AC80)

## The largest prime at one exact level for a Salem source

For a fixed Salem number in this range, let $p_j$ be the largest rational prime at which some root of $P$ has $J_3=j$, for $j=3^k$. Put $u=d-2$. Then, for every sufficiently large $j$,
~~~math
                         \ln p_j=jH+u\ln j+O_P(1).                    \tag{4}
~~~
More precisely there are positive constants $c_P,C_P$ such that with $V_j=e^{jH}j^u$, every degree-one root above $C_P V_{j/3}<p\le c_P V_j$ has $J_3=j$. Conversely $J_3=j$ requires $c_P V_{j/3}<p\le C_P V_j$ for large $j$.

Indeed at the two real embeddings geometric summation bounds the signed word by $O_P(e^{jH})$ and $O_P(1)$ respectively. Each of the $u$ other embeddings contributes at most $j$. Thus $p\le C_P V_j$ for every signed return at this power-of-three length, and all earlier powers are excluded above $C_P V_{j/3}$. At every scalar root the first full binary width is $(\ln p-u\ln\ln p)/H+O_P(1)$. Inverting the increasing function $jH+u\ln j$ shows that $p\le c_P V_j$ suffices for full support by $j$, uniformly over primes and roots for small enough $c_P$. Applying this also at $j/3$ proves the converse endpoint. By the prime ideal theorem there are degree-one primes in $(c_P V_j/2,c_PV_j)$ for every sufficiently large $j$. This proves (4). It also gives $\ln\max_R P^+(|\operatorname{Res}(P,R)|)=\ln V_j+O_P(1)$ over the length-$j$ sign words. The upper norm bound is identical and the qualifying degree-one prime supplies a word. [All-ideal Salem covering width](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

## Detecting a smaller measure by comparing two levels at the same prime

For a fixed Salem source in the indicated range, outside a set of rational primes of finite reciprocal sum there is the exact identity
~~~math
                     J_3(p,x)=C_3((\ln p)/H)                            \tag{5}
~~~
at every reducing root. Indeed the cutoffs in (4) differ from $\ln p=jH$ only in windows $|\ln p-jH|\le O_P(\ln(2j))$, one for each $j=3^k$. Off the union of these windows, $C_P V_{j/3}<p\le c_P V_j$ for the power $j=C_3((\ln p)/H)$ and all sufficiently large $p$. Each window has prime reciprocal sum $O_P(\ln(2j)/j)$ by covering it with $O_P(\ln(2j))$ ordinary dyads and applying the prime counting upper bound on each. Summation over $k$ converges.

Take two fixed Salem sources with log measures $H_1,H_2$ in the stated range. On the rational primes splitting completely in the joint Galois closure, weight each prime by $1/p$ and normalize by their total weight through $X$. Let $s=\log_3(H_2/H_1)$ and $u=s-\lfloor s\rfloor$. For any choices of reduction roots at such primes, the limiting distribution of the integer $\log_3(J_{3,1}/J_{3,2})$ is
~~~math
                \lfloor s\rfloor\ \text{with probability }1-u,
           \qquad \lfloor s\rfloor+1\ \text{with probability }u.       \tag{6}
~~~
The harmonic phase calculation above applies to the joint Galois closure since at unramified degree-one primes of that field all rational primes underneath split completely, each with the same number of lifts. Formula (5) now gives (6) by subtracting the two ceilings of arguments differing by $s$. In particular the harmonic proportion with a strictly later level for the first source is
~~~math
                  \min\{1,\max\{0,\log_3(H_2/H_1)\}\}.                 \tag{7}
~~~
A smaller Salem measure has a positive frequency of strict delays even when the two measures are arbitrarily close.

For a first source in arbitrary signature with $H_1<H_2$, (7) is still a **lower bound** for the lower limiting proportion, uniformly in the choices of roots. Apply (2) to the first source and (5) to the second, use (6)'s rounding calculation with $s=\log_3((1-\delta)H_2/H_1)$, and let $\delta\downarrow0$. Thus absence of a positive frequency of strict delays for every competitor would prove the fixed Salem benchmark optimal. Formula (7) is an equality when both sources are Salem.

For the weaker positive-gap question, even a sparse comparison with the fixed integer multiplier two is equivalent. At $x=2$ the ordinary support consists of all integers from zero to $2^j-1$ reduced modulo $p$. Hence $J_3(p,2)=C_3(\lceil\log_2p\rceil)$. A positive gap is equivalent to the existence of one integer $m\ge0$ such that for every fixed $P$ in the stated measure range there are arbitrarily large primes $p$ with a root $x$ satisfying
~~~math
                      J_3(p,x)\le 3^m J_3(p,2).                         \tag{8}
~~~
In fact a gap gives $L$ bounded below uniformly in the class. Choose one $bH$ bounded below in (3) at each source, for instance $bH=L/2$. Then a common $3^m$ compares the two rounded bounds at every reducing root outside the exceptional set for that source, and there are infinitely many reducing primes there. Conversely $J_3(p,2)<3\lceil\log_2p\rceil$ and the norm inequality at the observed level give $H\ge(\ln2)/3^{m+1}$ by letting just those witnessing primes grow. This test needs no control over the frequency or rate of appearance of its witnesses.
