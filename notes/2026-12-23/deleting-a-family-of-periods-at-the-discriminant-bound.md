# Deleting a family of periods at the discriminant bound

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$, with no torsion quotient of distinct conjugates. Write

~~~math
 \begin{aligned}
  H&=\ln M(P),\qquad Z=(9/(4H))^{1/3},\qquad L=\ln Z,
  \\ D&=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|,\qquad
  D_0=Z\left[L+\tfrac12\ln L+\tfrac12\ln(4/3)-25/36\right],
  \\ s_j&=\sum_{P(z)=0}\left(\frac z{\max(1,|z|)^2}\right)^j,\qquad
  e_j=\frac{|s_j|^2}{dj},\qquad E(I)=\sum_{j\in I}e_j .
 \end{aligned}
~~~

As $H\to0$ the [discriminant bound (7)–(8)](../2026-12-22/the-cost-of-close-pairs-in-the-degree-bound.md#the-cost-at-the-next-term) gives $`D\ge D_0-o(Z)`$. Here we ask how many frequencies are forced when the bound approaches equality. Throughout, $\delta\in(0,1)$ is fixed.

## Deleting all multiples

Suppose $D=O(ZL)$. Choose **any** set $\mathcal B$ of positive integers with

~~~math
      \sum_{b\in\mathcal B}\frac1b\le\frac{Z^{7-\delta}}d,\qquad
      \mathcal U=\{j\ge1:b\mid j\text{ for some }b\in\mathcal B\}.
~~~

Then uniformly in $\mathcal B$,

~~~math
     \boxed{\displaystyle
        E(\mathcal U\cap[1,d Z^6])
                    \ll_\delta (D-D_0)_++o(Z).}                       \tag{1}
~~~

The proof closes the initial set under multiples. The [sparse angular estimate](../2026-12-22/the-long-multiples-of-sparse-angular-frequencies.md) forces a second contribution outside this closed set at a later cutoff. The discriminants of the prime powers control precisely that later contribution.

At **leading equality** $D\sim ZL$ the cost is $o(ZL)$. At **next term equality** $`D\le D_0+o(Z)`$ it is $o(Z)$. In the second case, for each fixed $c>0$, even $\lfloor Z^{6-\delta}\rfloor$ arbitrary frequencies above $cd/Z$, together with all their multiples through $d Z^6$, contribute only $o(Z)$. This follows by applying (1) with $\delta/2$. The [first angular scale](../2026-12-22/a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#the-lower-bound) already requires energy $\gg Z$ through $4d/Z$.

## Consequences for the actual arguments

For measures $\mu,\nu$ of mass $d$ on the circle in turns, let $`D_2(\mu,\nu)`$ denote the $L^2$ norm of the function $x\mapsto(\mu-\nu)([0,x])$ after subtracting its mean. Let $\mu$ count the arguments of the roots of $P$. A measure of period $b$ here is positive, has mass $d$, and is invariant by rotation through $1/b$. Take $\nu$ to be any convex combination of such measures with periods in $\mathcal B$. Then

~~~math
 \boxed{\begin{aligned}
 D_2(\mu,\nu)&\gg_{\delta,\eta} Z^{1-\eta/2}\sqrt L
        &&\text{if } D\sim ZL,\quad b\ge d/Z^{5-\eta},
 \\ D_2(\mu,\nu)&\gg_{\delta,\eta}Z
        &&\text{if } D\le D_0+o(Z),\quad b\ge d/Z^{5-\eta}.
 \end{aligned}}                                                       \tag{2}
~~~

Here $`0<\eta\le1`$ is fixed. The period conditions apply to every component. In particular periods at least $d/Z^2$ allow up to $\lfloor Z^{5-\delta}\rfloor$ components in either assertion. The [earlier exclusion of rotational patterns (3)](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#the-estimate-at-the-next-term) concerns at most $cZ$ components of periods between $d/Z^2$ and $d$ and uses an additional upper bound on $\ln d$.

There is also a simultaneous conclusion for powered angles. Let

~~~math
    \mathcal P=\{p\text{ prime}: Z^2L/3\le p\le Z^2L/2\},
      \qquad N=|\mathcal P|\asymp Z^2 .
~~~

Write $`\mu_p`$ for the image of $\mu$ under multiplication by $p$ in turns. If $`D\le D_0+o(Z)`$, for every fixed $`0<\eta<1`$ all but at most $\eta N$ primes in $\mathcal P$ satisfy

~~~math
             \boxed{\displaystyle
                D_2(\mu_p,\nu_p)\gg_{\delta,\eta} Z^{3/2}L}            \tag{3}
~~~

for **every** mixture $`\nu_p`$ of at most $\lfloor Z^{3-\delta}\rfloor$ measures with periods at least $d/Z^4$. These choices can be made independently at every prime.

## The cost beyond the degree

Put $R=dZ^6$, $A=Z^{\delta/8}$, $K=\lfloor Ad\rfloor$. For a positive integer $a$ write

~~~math
       F_a(t)=\frac1d\sum_{j\ge1}e^{-jt/d}\frac{|s_{aj}|^2}j .
~~~

Use the [individual diagonal bounds (4)](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#keeping-the-individual-diagonal-errors), in particular

~~~math
                F_a(t)\le D-\ln t+2aH+t/2.                           \tag{4}
~~~

They imply

~~~math
               E((K,R])\ll(D-D_0)_++o(Z).                            \tag{5}
~~~

For clarity, the diagonal argument works even when the excess is greater than $Z$. For the weights there, $`u_1=1`$, $`W=\sum u_q\sim Z/2`$ and $`\sum u_q^2\to3/2`$. Take $`t_1=1/A`$ and $`t_q=Z^{-2}`$ on the primes. The weighted sum of the nonnegative errors in (4), with weights $`u_q^2`$, is bounded by

~~~math
      (D-D_0)\sum_q u_q^2-\sum_q u_q^2\ln t_q
                      +\tfrac W2\sum_q u_q t_q+o(Z)
                   \ll (D-D_0)_++O(L+Z/A)+o(Z).
~~~

The estimates are uniform here because the only dependence on the dampings is in the displayed terms. Hence $`F_1(1/A)\ge D-O((D-D_0)_+)-o(Z)`$. Subtract this from the upper bound $`F_1(Z^{-6})\le D+O(L)`$. The difference of exponential weights is bounded below by a positive constant for $`K<j\le R`$, proving (5). For instance, split at $2Ad$. In particular $E([1,R])=O(ZL)$ under our hypothesis.

## Projection at a later cutoff

Set

~~~math
    I=\mathcal U\cap[1,K],\qquad T=\lfloor d/H\rfloor,\qquad
    Q=Z^{\delta/8},\qquad J=\ln Q,\qquad F=\lceil dH^{-4}\rceil .
~~~

The reciprocal budget gives

~~~math
 \begin{aligned}
      d/Z^7&\le k\le K\quad(k\in I),\qquad
       |I|\le K\sum_b1/b\le A Z^{7-\delta},
      \\ \sum_{k\in I}k&\le K^2\sum_b1/b\le d Z^{7-3\delta/4}.
 \end{aligned}                                                        \tag{6}
~~~

We need the squared projection error $o(dZ)$ in place of a little-oh relative to $d ZL$. We give the details of this change and the change of cutoffs.

For a real unit vector $x$ on $I$ use [the weighted inverse (3)](../2026-12-22/the-long-multiples-of-sparse-angular-frequencies.md#a-weighted-inverse-on-the-small-primes) and the [full pullbacks (4)–(5)](../2026-12-22/the-long-multiples-of-sparse-angular-frequencies.md#keeping-the-full-pullback-on-the-large-primes) there. These steps require $KQ\le F$, $`(F/k)^{1/J}=O_\delta(1)`$ for $k\in I$, and $`|I|\le Q^B`$ for some fixed $B$, all true by (6). The resulting signed cyclotomic measure $\mathcal C$ has moments

~~~math
   \frac{\widehat{\mathcal C}(j)}{\sqrt j}
           =\sum_{\substack{k\in I\\k\mid j}}
                   x_k\,\frac{\beta_{j/k}}{\sqrt{j/k}},
       \qquad \beta_1=1,\qquad \beta_m=0\quad(1\lt m\le\sqrt Q).
~~~

Here $`\beta_m=\sum_{r\mid m}\mu_{\rm ar}(r)\psi(\ln r/J)`$ for the smooth cutoff of that proof, with $`\mu_{\rm ar}`$ the Möbius function. Its absolute coefficient mass satisfies

~~~math
          M_0^2\ll_\delta J^{-1}Q^2\sum_{k\in I}k
                      \ll_\delta d Z^{7-\delta/2}/L=o(F).              \tag{7}
~~~

Through every $V\ge F$ the squared norm of the moments divided by $\sqrt j$ is $`O_\delta(1+\ln(V/F)/J)`$, also for the two nonnegative parts separately. For each such part and prime $p\le Q$ the auxiliary measure $`\mathcal C'_p`$ from the pullback proof has the same bound with an extra factor $1/p$.

Put $\lambda=L^2/T$, $H'=H+d\lambda$, $`z_j=e^{-\lambda j}s_j/\sqrt j`$. Take the contracted folded Poisson measure $\sigma$ with moments $`\sqrt j\,z_j`$, and denote its image under the $`p`$th power map by $`\sigma_p`$. By (4),

~~~math
        \|z\|_2^2=d F_1(2d\lambda)=O(d Z L).
~~~

For $`\mathcal B_{\log}`$ the pairing by $`-\ln|1-z\overline w|`$ on the unit circle, the [resultant and pullback estimates](../2026-12-22/the-long-multiples-of-sparse-angular-frequencies.md#using-the-later-cutoff) give

~~~math
  \begin{aligned}
   \mathcal B_{\log}(\sigma_p,\sigma_r)
        &\le\mathbf1_{p=r}\|z\|_2^2+(p+r)dH',
   \\ H'M_0&\ge\mathcal B_{\log}(\sigma,\mathcal C)
        \\ &\ge\mathcal B_{\log}(\sigma_p,\mathcal C)
             +\mathcal B_{\log}(\sigma_p,\mathcal C'_p)-2pH'M_0 .
  \end{aligned}
~~~

Use the second line separately for the two nonnegative parts. The first line holds for primes $p,r$. Take the $m\gg L^3/\ln L$ primes in $[L^3,4L^3]$ by the prime number theorem, which are below $Q$ eventually. The energy of the mean of the $`\sigma_p`$ is at most $O(d Z L/m+L^3dH')=o(dZ)$, and the energy of each one is $O(d Z L)$. The mass term also satisfies $`L^3 H'M_0=o(\sqrt{dZ})`$ by (7) since $H'=O(L^2 Z^{-3})$.

When pairing against the cyclotomic measures it costs $o(\sqrt{dZ})$ to truncate at $T$. Indeed for $p=1$ or any of the primes just chosen the squared norm of the weighted moments on $`2^iT<j\le 2^{i+1}T`$ is at most

~~~math
          e^{-2^ipL^2}dF_p(pd\lambda)\ll e^{-2^iL^2}dZL
~~~

by (4). The squared norm from the other factor is $`O_\delta(1+i)`$ by the bound through $V=\max(F,2^{i+1}T)$. Sum the Cauchy–Schwarz bounds. Therefore averaging the preceding inequalities and using the extra factor $1/p$ for the squared norm of the auxiliary measures gives, after recombining signs,

~~~math
      \sup_{\|x\|_2=1}
         \left|\sum_{j\le T}z_j\widehat{\mathcal C}(j)/\sqrt j\right|
                                  =o(\sqrt{dZ}).                      \tag{8}
~~~

For the map from $x$ to the weighted moments through $T$ the norm is $`O_\delta(1)`$ by the estimate at $F$. Its submatrix on $I$ is the identity plus a bounded matrix supported on $j/k>\sqrt Q$. That added matrix is nilpotent of bounded order, since $Q^{n/2}>KZ^7/d$ for a sufficiently large $n$ depending only on $\delta$. Hence the inverse on $I$ is bounded. Every nonzero row outside $I$ has index **above $K$**, by closure under multiples through $K$. Applying the inverse transpose to (8) yields

~~~math
      \|z_I\|_2\ll_\delta\|z_{(K,T]}\|_2+o(\sqrt{dZ}).
~~~

As $\lambda K=o(1)$ and $`T<R`$, (5) now proves (1), including the portion beyond $K$. If $I$ is empty (5) already suffices.

## From deletion to angular discrepancy

For an integer $a\ge1$ let $`\mu_a`$ count the arguments of the $`a`$th powers. Let $\nu$ be a mixture of measures of periods at least $`b_*`$, and let $I'$ consist of positive integers at most $X$ divisible by none of these periods. The [transport inequality (10)–(11)](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#frequencies-outside-rotational-patterns) gives

~~~math
   \left(\sum_{j\in I'}\frac{|s_{aj}|^2}{dj}\right)^{1/2}
       \le\sqrt{(1+X/b_*)aH}
                    +C\sqrt{X/d}\,D_2(\mu_a,\nu).                    \tag{9}
~~~

Indeed the folded moments of the powered conjugates are $`s_{aj}`$ and their log measure is $aH$ by the quotient hypothesis. The Fourier coefficients of the mixture vanish on $I'$. For each component, the frequencies of any analytic polynomial on $[1,X]$ split into orthogonal classes modulo its period $b$, with at most $1+X/b$ frequencies per class. This verifies the required integral bound with constant $`1+X/b_*`$ after averaging.

At leading equality put $X=d/Z^{1-\eta}$. The [short cutoff lower bound (3)](../2026-12-22/which-multiples-must-carry-the-angular-energy.md#partial-sums-and-abel-weights) gives $`E([1,X])\gg_\eta ZL`$ since $XZ/d=Z^\eta$. By (1) this remains true after deleting $\mathcal U$. Take $a=1$ in (9). Then $`(1+X/b_*)H=O(Z)`$ for $`b_*\ge d/Z^{5-\eta}`$. This gives the first part of (2).

At next term equality use $X=4d/Z$ and the first scale lower bound $E([1,X])\gg Z$ recalled above. Deletion costs $o(Z)$, while $`(1+X/b_*)H=O(Z^{1-\eta})`$. Equation (9) gives the second part of (2).

## Independent deletions at prime powers

Assume $`D\le D_0+o(Z)`$. At each $p\in\mathcal P$ prescribe a set $`\mathcal B_p`$ of periods, writing $`\mathcal U_p`$ for the union of their multiples. Use the combined budget

~~~math
             \sum_{p\in\mathcal P}\sum_{b\in\mathcal B_p}
                                  \frac1{pb}\le Z^{7-\delta}/d .
~~~

Then

~~~math
    \boxed{\displaystyle
       \frac1N\sum_{p\in\mathcal P}
            \sum_{\substack{j\in\mathcal U_p\\pj\le d Z^6}}
                      \frac{|s_{pj}|^2}{dj}=o(ZL).}                   \tag{10}
~~~

To prove this take $`\mathcal B=\bigcup_p p\mathcal B_p`$ in (1), and let $r(n)$ count the primes of $\mathcal P$ dividing $n$. The [second factorial moment estimate (7)–(8)](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#how-often-one-frequency-can-occur) gives

~~~math
       \sum_{n\le d Z^6} r(n)(r(n)-1)e_n\ll Z .
~~~

For instance, for two distinct primes $p,q$ the contribution on their common multiples is at most $`e F_{pq}(Z^{-6})/(pq)`$ by positivity. Summing (4) over the pairs gives the estimate. By (1) and Cauchy–Schwarz, with $I''=\mathcal U\cap[1,d Z^6]$,

~~~math
       \sum_{n\in I''}r(n)e_n\le E(I'')+O(\sqrt{Z E(I'')})=o(Z).
~~~

Each term in the double sum in (10) is $`p e_{pj}`$. Thus the average is bounded by $Z^2 L/(2N)$ times the last sum, proving (10).

For (3), all the allowed lists together obey the budget, since each contributes at most $Z^{3-\delta} Z^4/(dp)$ and $`\sum_{p\in\mathcal P}1/p=O(1/L)`$. At each prime we can choose a list maximizing the deleted energy up to $d Z^6/p$, as larger periods have no effect. Hence all but $o(N)$ primes lose less than $ZL/4$ for every such list. Choose a sufficiently large fixed $`A_1`$ in terms of $\eta$. By the [powered energy estimate (1)](../2026-12-22/early-angular-energy-of-the-powered-polynomials.md#the-estimate-at-the-next-term), all but at most $\eta N/2$ primes have full energy at least $ZL/2$ through $`A_1d/p`$. In (9) take $a=p$ and $`X=A_1d/p`$. The surviving energy is at least $ZL/4$ outside the two exceptional sets, and

~~~math
               (1+X/b_*)pH\ll_{A_1} Z=o(ZL).
~~~

This proves (3) since $p\asymp Z^2L$.

These exclusions use near equality in the discriminant bound. They leave open whether a sequence of small measures can avoid that range, or whether the required dispersed angular energy can occur there.
