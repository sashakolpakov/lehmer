# The price of disjointness from two neighbouring subset collisions

Let $x_1,\ldots,x_n$ be any list in a finite abelian group. Choose two uniform $m$-subsets of the positions, independently. Write $C_m$ for the probability their sums agree, and $D_m$ for the same probability conditional on disjointness. Use $C_0=D_0=1$. We give a comparison at **exactly** $m$ in terms of these probabilities at the preceding size.

## The comparison

Let $m\to\infty$ with $m/n\to0$ and $C_m\ge e^{-Am}$ for some fixed $A>0$. Set $\lambda=m^2/n$ and $\epsilon=1/m+m/n$. Then $D_m>0$ eventually and

~~~math
 \boxed{\displaystyle
   \frac{D_{m-1}}{D_m}-1-O_A(\epsilon)
      \ \le\ \frac1\lambda\ln\frac{C_m}{D_m}
      \ \le\ \frac{C_{m-1}}{C_m}-1+O_A(\epsilon).}                  \tag{1}
~~~

The two adjacent ratios are bounded in terms of $A$. In particular,

~~~math
 \boxed{\displaystyle
    D_m\ge C_m\exp\left[-\lambda
       \left(C_m^{-1/m}-1+
             O_A\left(\frac{1}{m}+\frac mn\right)\right)\right].} \tag{2}
~~~

These estimates hold throughout the ranges $\lambda\to0$, $\lambda\asymp1$ and $\lambda\to\infty$. The hypothesis follows if the number of possible sums on $m$-sets alone is at most $e^{Am}$, by Cauchy–Schwarz. There is no need for a lift or a degree bound.

For example, at a prime with the ordinary powers as the list, put $S$ equal to the log number of all binary sums and $b=\lceil S/\ln2\rceil$. If $S\to\infty$, $S=o(n)$ and $m$ is nearest $b/2$, then $C_m\ge e^{-S}$ and (2) gives

~~~math
                    D_m\ge C_m\exp(-(3+o(1))m^2/n).
~~~

The price can be smaller. If both adjacent ratios have a common limit $u$, then $\ln(C_m/D_m)=(u-1+o(1))m^2/n$ by (1).

## Recording the intersection

Write $p_i$ for the probability that the intersection has size $i$. After deleting it the two parts are uniformly distributed among disjoint ordered pairs of $(m-i)$-sets. Consequently

~~~math
    Z(t)=\sum_{i=0}^m p_i t^i D_{m-i},\qquad
    p_i=\frac{\binom mi\binom{n-m}{m-i}}{\binom nm},
    \qquad Z(1)=C_m,\quad Z(0)=p_0 D_m .                             \tag{3}
~~~

The relevant logarithmic slopes at the two ends are

~~~math
 \begin{aligned}
    \frac{Z'(0)}{Z(0)}
       &=\frac{m^2}{n-2m+1}\frac{D_{m-1}}{D_m},
    \\ \frac{Z'(1)}{Z(1)}
       &=(1+O(m/n))\lambda\frac{C_{m-1}}{C_m}.
 \end{aligned}                                                       \tag{4}
~~~

The first will be used after positivity is proved. For the second, $(i+1)p_{i+1}$ is $\lambda$ times the corresponding overlap probability at size $m-1$ on $n-1$ sites by marking a common element. The ratio of this latter probability to the one at size $m-1$ on $n$ sites equals $n(n-2m+i+2)/(n-m+1)^2=1+O(m/n)$ uniformly. In this comparison the $D_{m-1-i}$ are kept on the original list throughout.

## A positive part of the Fourier integral

Take a uniform character $\chi$ and an independent uniform rotation $\theta$. Put $z_j=\Re(e^{\mathrm i\theta}\chi(x_j))$ and $v=|n^{-1}\sum_j z_j|$. Let $f_h$ be the average of products of $h$ distinct $z_j$ over uniform $h$-sets. As in the [positive walk comparison](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#paying-for-disjointness-at-the-same-size),

~~~math
                d_s=\frac{f_{2s}}{\beta_s},\qquad
                \beta_s=4^{-s}\binom{2s}{s},\qquad
                \mathbb E d_s=D_s .
~~~

Indeed the rotation keeps only balanced sign choices and the character imposes the equality. We have $|d_s|\ll\sqrt{m+1}$ for $0\le s\le m$.

Choose a small fixed $\alpha>0$ depending on $A$. On $v\ge\alpha$, reverse all signs if needed before using odd indices. Uniformly through $1\le h\le 2m$ the successive ratios of the reoriented $f_h$ satisfy

~~~math
             \frac{f_h}{f_{h-1}}=v+O_\alpha(m/n)>0,\qquad
             f_h\le v^h .                                           \tag{5}
~~~

The upper bound is Newton's inequality. For a direct verification of the ratio estimate, let $e_h=\binom nh f_h$ after reorientation. Newton's identities give

~~~math
         h e_h=nv e_{h-1}
              +\sum_{i=2}^h(-1)^{i-1}\left(\sum_j z_j^i\right)e_{h-i}.
~~~

Induct assuming $f_u/f_{u-1}\ge\alpha/2$ for $u<h$. Then $e_{h-i}/e_{h-1}\le (C_\alpha m/n)^{i-1}$ by the binomial ratios. The displayed sum is $O_\alpha(m)e_{h-1}$, closing the induction after division by $(n-h+1)e_{h-1}$.

On $v<\alpha$ and $m/2\le s\le m$ we can ensure $|d_s|\le e^{-(A+6)m}$ eventually. Indeed bound the coefficient of degree $h=2s$ in $\prod_j(1+z_j w)$ on $|w|=h/(\alpha n)$. Its modulus after dividing by $\binom nh$ is bounded by

~~~math
          \alpha^h\exp(h+O_\alpha(h^2/n)),
~~~

using $\ln|1+u|\le\Re u+O(|u|^2)$ for $|u|\le1/2$. This suffices upon taking $\alpha$ small.

Set $R(t)=\sum_i p_i t^i d_{m-i}$, depending on the angles, and let $\bar Z(t)$ be the integral of $R(t)$ over $v\ge\alpha$. For $0\le t\le1$,

~~~math
       |Z(t)-\bar Z(t)|\le e^{-(A+4)m},\qquad
       |Z'(t)-\bar Z'(t)|\le\lambda e^{-(A+4)m}.                      \tag{6}
~~~

The terms $i\le m/2$ follow by the small-$`v`$ bound and $\sum i p_i=\lambda$. For the other terms use $\sum_{i>m/2} i p_i\le\lambda e^{-\omega(m)}$ by marking a common element as in (4). Indeed the probability of an overlap of at least $h=\lfloor m/2\rfloor$ on the smaller input is at most $\binom{m-1}h((m-1)/(n-1))^h$. The derivative error in (6) retains the factor $\lambda$ even at very small overlap means.

## Nearly constant slopes before averaging

At fixed angles with $v\ge\alpha$ put $a_i=p_i d_{m-i}>0$. By (5) and the ratio of central binomial factors, for $s=m-i\ge1$,

~~~math
 \begin{aligned}
        \frac{(i+1)a_{i+1}}{a_i}
          &=\frac{s^2}{n-2m+i+1}
              \left(1-\frac1{2s}\right)v^{-2}(1+O_A(m/n))
          \\ &=\lambda\left(v^{-2}
                  +O_A\left(\frac mn+\frac{i+1}m\right)\right).
 \end{aligned}
~~~

The second line still holds for $i=m$ if $a_{m+1}=0$. Average with weights $a_i t^i/R(t)$ for $0\le t\le1$. The left side averages to $R'(t)/R(t)=O_A(\lambda)$, so the mean of $i$ is $tR'(t)/R(t)=O_A(\lambda)$. Substituting in the error gives

~~~math
                \frac{R'(t)}{R(t)}
                    =\lambda(v^{-2}+O_A(\epsilon)).                  \tag{7}
~~~

It follows in particular that $\bar Z(t)\ge\bar Z(1)e^{-O_A(\lambda)}\ge e^{-(A+1)m}$ eventually. Thus $Z(t)>0$ throughout by (6), and the two logarithmic derivatives differ by $O_A(\lambda e^{-2m})$. This proves positivity of $D_m$. The logarithmic derivative bound also proves the boundedness of both ratios by (4).

Let $\nu_t$ be the probability with density $R(t)/\bar Z(t)$ on $v\ge\alpha$ relative to the original angular measure. Jensen at each endpoint gives

~~~math
     \mathbb E_{\nu_0}\ln\frac{R(1)}{R(0)}
         \le\ln\frac{\bar Z(1)}{\bar Z(0)}
         \le\mathbb E_{\nu_1}\ln\frac{R(1)}{R(0)} .
~~~

By (7) either endpoint expectation is $\lambda\mathbb E_{\nu_t}v^{-2}+O_A(\lambda\epsilon)$ for the corresponding $t$. This equals $\bar Z'(t)/\bar Z(t)+O_A(\lambda\epsilon)$ by averaging (7) again. We can replace $\bar Z$ by $Z$ everywhere at this error by integrating the logarithmic derivative difference. Now $\ln p_0=-\lambda+O(\lambda m/n)$ by multiplying the probabilities of avoiding a fixed $m$-set. Equations (3) and (4) prove (1).

## Removing the angular weight

Write $w=|n^{-1}\sum_j\chi(x_j)|$ so that $v=w|\cos\psi|$ after shifting the rotation. By (5) and (7),

~~~math
       R(1)=e^{O_A(\lambda)}\,v^{2m}/\beta_m
                    \qquad(v\ge\alpha),
~~~

with the exponential factor bounded above and below. After averaging over the rotation the contribution at a fixed character is therefore at most $e^{O_A(\lambda)}w^{2m}$, since $\mathbb E_\psi\cos^{2m}\psi=\beta_m$. Raising this inequality to power $1/m$ and using concavity of $u^{1-1/m}$ on the character average gives

~~~math
             \mathbb E_{\nu_1} w^{-2}
                   \le e^{O_A(m/n)}\bar Z(1)^{-1/m}.
~~~

To replace $w$ by $v$, note that $\mathbb E_\chi w^{2m}\le e^{O_A(\lambda)}\bar Z(1)+\alpha^{2m}/\beta_m$, integrating the lower bound and adding back the omitted rotations. Also

~~~math
      \mathbb E_\psi
          \left[e^{m\sin^2\psi/2}\cos^{2m}\psi\right]
               \le\mathbb E_\psi e^{-m\sin^2\psi/2}\ll\beta_m
~~~

by Gaussian integration near the two zeros of the sine. Hence $\mathbb E_{\nu_1}e^{m\sin^2\psi/2}\ll e^{O_A(\lambda)}$, using the choice of $\alpha$ and $\bar Z(1)\ge e^{-(A+1)m}$. Jensen gives $\mathbb E_{\nu_1}\sin^2\psi=O_A(\epsilon)$. Since $v^{-2}-w^{-2}=v^{-2}\sin^2\psi$ on this support, we have

~~~math
          \frac{C_{m-1}}{C_m}
               =\mathbb E_{\nu_1}v^{-2}+O_A(\epsilon)
               \le C_m^{-1/m}+O_A(\epsilon).
~~~

Here we used (4), (6), (7) and $C_m^{-1/m}\le e^A$. Substituting in (1) proves (2).

## Successful supports at this exact size

In this section assume the group has odd order. Let $g_{2m}$ be the number of $2m$-sets admitting a partition into two equal parts with equal sum. Write

~~~math
           L_s=\binom ns^2 C_s,\qquad
           P_m=\binom n{2m}\binom{2m}m D_m .
~~~

The $L_s$ count ordered collisions of two $s$-sets without excluding overlaps. The integer $P_m$ counts the disjoint ordered collisions. Consequently $P_m/L_m=p_0D_m/C_m$. We obtain a lower bound using only the ordinary collisions,

~~~math
   \boxed{\displaystyle
         g_{2m}\ge
       \frac{L_m^2}{\sum_{a=0}^m L_a L_{m-a}}
          \exp\left(-2\lambda
            \left(\frac{C_{m-1}}{C_m}+O_A(\epsilon)\right)\right).}     \tag{8}
~~~

In fact for any $m$ the same fraction with numerator $P_m^2$ instead and no exponential is a lower bound. Let $T(V)$ count balanced zero signings on the $2m$-set $V$. Then $\sum T(V)=P_m$ and $\sum T(V)^2\le\sum_a L_a L_{m-a}$. To verify the latter, split two signings into the positions of agreement and disagreement. Each part has a balanced signing given by the first signs. Its doubled reading vanishes, so this argument requires that multiplication by two is injective on the group, as at an odd prime. Counting the two ordered collisions while dropping all disjointness requirements gives the bound. Apply Cauchy–Schwarz and then (1).

One can use a higher moment in place of the convolution. For any fixed $u>1$, with $\mathbb E_{2m}$ denoting expectation on uniform $2m$-sets, Hölder gives

~~~math
 \frac{g_{2m}}{\binom n{2m}}
   \ge \left(
       \frac{(\beta_m C_m)^u}
            {\mathbb E_{2m} \big[(2^{-2m}T(V))^u\big]}
       \right)^{1/(u-1)}
       \exp\left(-\frac{u\lambda}{u-1}
          \left(\frac{C_{m-1}}{C_m}-1+O_A(\epsilon)\right)\right).    \tag{9}
~~~

Indeed $\mathbb E_{2m}(2^{-2m}T(V))=\beta_m D_m$. This allows the actual collision entropy $-\ln C_m$ to replace the log number of distinct sums in lower bounds on a prescribed layer. It does not itself bound the higher moment or exclude uniform near-equality in the energy doubling test.

## Attainment at one size

Now take the powers in an odd prime field and $M=n\sigma\to\infty$, $\sigma\to0$, as in the [fractional moment bound on one layer](the-energy-polynomial-between-a-sparse-entropy-and-an-ordinary-collision.md#the-fractional-moment-on-one-layer). Thus $\sigma$ is at most the local unit cutoff there, or is the log measure of a lifting unit preserving all binary equalities. For $2m/M\to u\in(0,\infty)$ define

~~~math
       v_*=\min(1,u),\qquad I(u)=v_*-u\ln v_* .
~~~

Then $\liminf (-\ln C_m)/M\ge I(u)$. If $-\ln C_m=MI(u)+o(M)$ at this **one size**, then

~~~math
 \boxed{\begin{aligned}
          \frac{n}{m^2}\ln\frac{C_m}{D_m}
                    &\longrightarrow v_*^{-2}-1,
          \\ \frac1M\ln\frac{g_{2m}}{\binom n{2m}}
                    &\longrightarrow -(I(u)-u\ln2)_+ .
 \end{aligned}}                                                      \tag{10}
~~~

In particular the hypothesis holds for $u\ge1$ whenever $\min(S,B)/M\to1$, with $S$ the log support of all binary sums and $B$ the negative log probability of equal size and sum for two independent fair binary words. In that case excluding overlaps costs $o(m^2/n)$ in the log even if $m^2/n$ diverges.

For the proof, write $U_j=\mathbb E v^{2j}$ in the angular experiment above, for each $j$. For $2j/M\to y>0$ we have

~~~math
                   \limsup M^{-1}\ln U_j\le-I(y).
~~~

Indeed (5) bounds the contribution from $v\ge\alpha$ by $e^{O_\alpha(j^2/n)}$ times the corresponding integral of $f_{2j}$. The latter integral is at most $\beta_j D_j+e^{-A'j}$ for any fixed $A'$ chosen in advance, taking $\alpha$ sufficiently small. The omitted part of $U_j$ is at most $\alpha^{2j}$. Now $\beta_j D_j$ is bounded by the cited fractional moment estimate at order one, with exponent $-I(y)$. Also $\liminf(-\ln C_m)/M\ge I(u)$ by (2) on any subsequence where $-\ln C_m=O(M)$.

At attainment take $A$ fixed sufficiently large in (1)–(7). The measure $\nu_t$ for $t=0,1$ has density at most $e^{MI(u)+o(M)}v^{2m}$ by (5)–(7) and $\ln\beta_m=o(M)$. Under both measures $v$ concentrates at $`v_*`$. Indeed for any fixed $\rho>0$ the upper tail $`v\ge v_*e^\rho`$ is bounded by

~~~math
          \exp\left(M\{I(u)-I(u+h)-h(\ln v_*+\rho)+o(1)\}\right)
~~~

by using $U_{m+\lfloor hM/2\rfloor}$ with small fixed $h>0$. For the lower tail $`v\le v_*e^{-\rho}`$ use $-h$ in place of $h$ and $-\rho$ in place of $\rho$. Both exponents are strictly negative for sufficiently small $h$, since $`I'(u)=-\ln v_*`$ also at $u=1$. As $v\ge\alpha$ under both measures, both adjacent ratios in (1) tend to $`v_*^{-2}`$ by (4), (6), (7). This proves the first conclusion of (10).

For the second conclusion the direct upper bound uses $g_{2m}\le P_m$. In (9) take the moment order $1+t$ with $0<t<1$. By the cited fractional moment bound we obtain, writing

~~~math
      \Phi(t)=\max_{a,b\ge0,\ a+b\le1}
                   \{u\ln(a+2^t b)-a-(1+t)b\},
~~~

the lower bound $(-(1+t)I(u)+tu\ln2-\Phi(t))/t$ on the limit inferior. We have $\Phi(0)=-I(u)$ and $`\Phi'(0+)=(u\ln2-v_*)_+`$. Indeed the maximizers at zero have $`a+b=v_*`$, and the right derivative is the largest partial derivative in $t$ there, namely the maximum of $`b(u\ln2/v_*-1)`$. This follows by evaluating at each maximizer at zero and, for the reverse inequality, taking limit points of maximizers at $t\downarrow0$. Let $t$ decrease to zero. Since $I(u)=1$ for $u\ge1$ and $`u\ln2<v_*`$ for $u<1$, the result is the second line of (10).

Finally take $u\ge1$ with $\min(S,B)=M+o(M)$. The bound $C_m\ge e^{-S}$ suffices if $S$ is the minimum. For $B$ one has

~~~math
     e^{-B}=\mathbb E_{\chi,\theta}\prod_j\frac{1+z_j}{2}
          \le \mathbb E\left(\frac{1+v}2\right)^n
          \le U_m+(3/4)^n .
~~~

Here arithmetic-geometric mean proves the first inequality, and on $1/2\le v\le1$ we have $((1+v)/2)^n\le v^{2m}$ eventually since $m/n\to0$. By (5) and the small-$`v`$ estimate as above, $D_m\ge e^{-M-o(M)}$ when $B$ is the minimum. Now $C_m\ge p_0 D_m$ proves attainment.

## The whole overlap distribution at attainment

Let $J$ be the intersection size of the two independent $m$-sets conditioned on agreement of sums. Under the same attainment hypothesis as (10), for every fixed $t\ge0$,

~~~math
          \lambda^{-1}\ln\mathbb E[t^J]
                    \longrightarrow (t-1)v_*^{-2},
              \qquad \lambda=m^2/n,                                 \tag{11}
~~~

where $0^0=1$. Thus if $\lambda\to L<\infty$, $J$ converges in distribution to a Poisson variable of mean $`L v_*^{-2}`$. If $\lambda\to\infty$ then $`J/\lambda\to v_*^{-2}`$ in probability with exponentially small tails on scale $\lambda$ at any fixed positive deviation, by exponential Markov with $t$ close to one on each side.

Indeed the probability generating function is $Z(t)/Z(1)$. Equations (6) and (7) extend to every fixed interval $[0,T]$, $T>1$. For (6) choose $\alpha$ still smaller, applying the bound for small $v$ with $A+\ln T+1$ in place of $A$ to absorb $T^m$. In (7) the bound on the mean of $i$ becomes $O_{A,T}(\lambda)$ with constants also depending on this choice of $\alpha$. Since $\lambda=o(M)$, the same exponential concentration of $v$ at $`v_*`$ holds uniformly for the tilted measures $\nu_t$ on the entire interval. Averaging (7) and using the derivative bound in (6) therefore gives $`Z'(t)/Z(t)=\lambda(v_*^{-2}+o(1))`$ uniformly. Integrate from one to $t$ to prove (11).

The argument for (11) uses only the local angular moment upper bound and attainment. Whenever $u\ge1$ and $\min(S,B)/M\to1$, the conditional overlap has the same limiting log generating function on this scale as the unconditioned overlap.
