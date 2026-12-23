# Two prime factors and the ordinary count at the last stride

At $B=2^n$ write $`t=T_n`$ for the [largest passing stride](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts). The cutoff on the joint log count is $\lambda B$ with $\lambda=(\ln 2)/150$. Let $S(y,m)$ be the natural logarithm of the number of ordinary subset sums of $1,y,\ldots,y^{m-1}$ in the input prime field.

**Theorem.** Suppose $`T_n\to\infty`$. With exceptions of natural density zero, **every** input passing at $t$ satisfies

~~~math
 \boxed{\displaystyle
   \max_{B/t^{1.01}\le m\le B}
                  \left|\frac{t S(x,m)}m-\lambda\right|=o(1).}       \tag{1}
~~~

This includes the shortest rows used by the test. The [earlier range](ordinary-counts-at-shorter-lengths-and-many-powers.md#finite-consequences) stopped at exponents below $2/3$. More precisely let

~~~math
 n^+=n+\lceil10\log_2(n+2)\rceil,\quad K=T_{n^+}-t+1,\quad Z=\ln t .
~~~

For all sufficiently large $t$ we require only

~~~math
                 K\le t^{.67},\qquad
          \left(K\le t^{.485}\quad\text{or}\quad nK\le t^{1.005}\right).          \tag{2}
~~~

Under (2), for the lifted log measure $H$ of any passing input at $t$,

~~~math
 \boxed{\displaystyle
   0\le S(x,m)-mH\ll B t^{-2.02}Z^2\qquad(1\le m\le B).}             \tag{3}
~~~

Thus the log of the product of the sizes of **all** the individual row supports through stride $t$ differs from the joint log count by $O(Bt^{-.02}Z^2)$. Indeed the sum of the row lengths is $Bt$, there are $t(t+1)/2$ rows, and the joint log count is at least $BtH$. This conclusion deals with supports despite all rows coming from the same word.

## The contradiction assumption

We use [the intermediate array and bounds (4)–(5)](ordinary-counts-at-shorter-lengths-and-many-powers.md#the-intermediate-array). The lift is $P(X^e)$ with $P$ irreducible of degree $d$, log measure $H$, and with degree preserved by every map $\alpha\mapsto\alpha^p$ for $p$ prime. Let $L=\lceil B/e\rceil$. For some $s\asymp t/Z$ put

~~~math
 Q=\prod_{i\le s}P(X^i),\quad G=QNC,\quad
 w=Ls^9,\quad W=Ls^{11},\quad X=s^2 J_P(w).
~~~

Here $G$ is the fitted gcd, $C$ the cyclotomic part of the correction and $N$ its nontorsion part. For any unit polynomial $F$ let $`d_F=\deg F`$, $`H_F=\ln M(F)`$, $`J_F(v)`$ the log covolume of the first $v$ shifts less $`vH_F`$, and $`L_F=J_F(W)+d_F`$. We have

~~~math
 \begin{aligned}
   tH&=\lambda+O(K/t),& d&\ll LK/t^3,&
    h_B&\gg1/t,\qquad H/h_B=1+o(1),
   \\ D&:=d_G\le L_G\ll LK Z^4/t,& H_N&\ll K/t,&
    \sum_{F\mid N}m_F H_F/h_B&\ll K,
 \end{aligned} \tag{4}
~~~

where the sum is over distinct monic irreducibles, with multiplicities $`m_F`$, and $`h_B`$ is the least positive log measure of a unit through degree $B$. For the ratio use [the later-width bound (4)](from-the-maximal-stride-to-one-ordinary-sum.md#a-simultaneous-finite-estimate).

We prove $`X<Lt^{-.02}`$ eventually. For $K\le t^{.485}$ this follows directly from [the earlier (6)](ordinary-counts-at-shorter-lengths-and-many-powers.md#bounding-the-shift-determinant), since $K^2 Z^{24}/t=o(t^{-.02})$. Otherwise assume along a sequence

~~~math
         X\ge Lt^{-.02},\qquad nK\le t^{1.005},\qquad n\le t^{.52}.      \tag{5}
~~~

Use the [circle pairing and potential comparisons (5)](many-distinct-factors-in-a-short-common-collision.md#energy-estimates). Its kernel is $`-\ln|1-e^{2\pi i x}|`$ in turns. Write $\mathcal B$ for the pairing, $`\|f\|^2=\mathcal B(f,f)`$, $`f_j`$ for pushforward by multiplication by $j$, $`j^*f(x)=jf(jx)`$, $`\mu_F`$ for the sum of Poisson measures at the folded roots, and $`\nu_F`$ for the optimizing density at $W$. For any nonnegative test of mass $m$ and cap $a$,

~~~math
        -m\delta_F\le\mathcal B(\mu_F-\nu_F,f)
                      \le(a-m)\delta_F,\qquad
   \delta_F\ll L_F/W,\qquad \|\nu_F\|^2\le2L_F .
~~~

For $P$ use instead $\nu,\delta$ at $w$. Put $`A=\|\nu\|^2`$, $\xi=d(H+\delta)$ and $`\rho=\sum_{i\le s}i^*\nu`$. Equations (4)–(5) give

~~~math
 \begin{aligned}
   &A\sim 2X/s^2,\quad \delta\ll X/(Ls^{11}),\quad
         s^3\xi/X\ll Kt^{-.98}+s^{-8}\ll t^{-.31},
   \\ &D/X\ll K Z^4 t^{-.98},\qquad
     nD/X\ll t^{.025} Z^4,\qquad nDK/X\ll t^{.695} Z^4.
 \end{aligned} \tag{6}
~~~

Here $s^2d=o(X)$ and $`w\delta=o(J_P(w))`$ by the sharper potential bound. For $a\ne b$ one has $`\mathcal B(\nu_a,\nu_b)\le(a+b)\xi`$ by distinct root heights. Also $`\|\nu_a\|^2\le a A`$ and, when powering is injective on the roots, $`\|\nu_a\|^2\le A+2a\xi`$ by [rotation (8)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density). The identity
$`\mathcal B(i^*\nu,j^*\nu)=g\mathcal B(\nu_{i/g},\nu_{j/g})`$ for $g=\gcd(i,j)$ gives $`\|\rho\|^2\ll s^2 A+s^3\xi\ll X`$.

The [two widths argument](the-cost-of-all-substitutions-at-a-first-success.md#transferring-the-quadratic-estimate-to-the-determinant) gives $`L_Q\ll X`$ using this upper bound and $(sw+D)s\delta\ll X$. Product comparison gives $`L_{NC}\ll L_G+L_Q\ll X`$. Now [separation by averaged powered correlations](separating-cyclotomic-factors-by-averaging-powered-correlations.md) yields

~~~math
                            L_N+L_C\ll X t^{.04}.                  \tag{7}
~~~

All degree caps in that estimate hold by (4), and $Lt^5\le W\le\exp(O(n))$.

## How many powered images have to be separated

Call an irreducible $F$ full at a prime $q$ when $`F(X)=F_0(X^q)`$. For a root $\alpha$ this means $`e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]=q`$. We will use two elementary bounds.

* For any set of primes in $[u,2u]$, $u>2$, at which $F$ is not full, let $b$ be their product. Then $`e_b\le H_F/h_B`$ when $`d_F\le B`$. Indeed $`e_b\mid\varphi(b)`$ by [cyclotomic containment (1)](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md), and the primes in the interval are odd with none dividing another minus one. Thus $`\gcd(b,e_b)=1`$. The relative norm of $\alpha$ to $\mathbb Q(\alpha^b)$ raised to $b$ is $`(\alpha^b)^{e_b}`$. Bézout gives a $`b`$th root of $\alpha^b$ in this field. It generates the field and has log measure $`H_F/e_b`$.
* Suppose $\alpha^q=\beta^{q'}=\theta$ for distinct primes, with $F$ the minimal polynomial of $\alpha$ nonfull at $q$ and $F'$ that of $\beta$ nonfull at $q'$. The same norm argument supplies both a $`q`$th and a $`q'`$th root of $\theta$ in $\mathbb Q(\theta)$, hence a $`(qq')`$th root. Its log measure is $`H_F/(q'e_q)`$ and also $`H_{F'}/(q e_{q'}(\beta))`$. Thus
  $`H_F\ge q'h_B`$ and $`H_{F'}\ge q h_B`$.

Set

~~~math
           U=t^{.62},\qquad V=s/U,\qquad
       U\le q\le1.1U,\qquad .6V\le r\le .8V
~~~

using primes in both ranges. In particular $`s/2<qr<s`$ and $V\asymp t^{.38}/Z$. For each $q$ write $`N=U_q B_q`$ where $`B_q`$ consists of all factors full at $q$, with multiplicity.

Discard $q$ involved in any coincidence of distinct powers between $`U_q`$ and $`U_{q'}`$ at $q,q'$ respectively. By the second bound above both irreducibles must have log measure at least $`U h_B`$. There are $O(K/U)$ such factors. For each ordered pair their root heights determine $q/q'$ uniquely so this costs $O((K/U)^2)$ primes.

Let $`k_F`$ be the number of primes of the **original** $q$ interval at which the factor $F$ of $N$ is full. Discard also each $q$ with

~~~math
             \sum_{\substack{F\mid B_q\\ k_F=1}}m_F H_F/h_B>t^{.085}.
~~~

There are $O(K t^{-.085})$ such primes because these lists are disjoint. Both costs are $o(U/Z)$, leaving a set $\mathcal P$ of size $\asymp U/Z$. Use the whole interval of primes $r$, denoted by $\mathcal R$, of size $\asymp V/Z$, by the prime number theorem.

There may be collisions **within** a powered list $`U_q`$. Write $`I_q^*(U_q)`$ for the number of ordered pairs of distinct roots with equal $`q`$th powers, counted with multiplicities. There is a bound for their sum,

~~~math
                    \sum_{q\in\mathcal P} I_q^*(U_q)\ll DK .         \tag{8}
~~~

Indeed fix a root $\alpha$ of $N$, and fix one irreducible $F\mid N$ for the second root. Take $b$ the product of the primes in $\mathcal P$ at which $F$ is nonfull. All possible second roots of $F$ lie over $\alpha^b$ after powering by $b$. By the first bound there are at most $`H_F/h_B`$ such roots, and any root different from $\alpha$ qualifies at just one prime. Multiply by $`m_F`$ and sum using (4). This argument counts each possible partner once, even if a large set of different primes has collisions.

## A test on products of two primes

Use

~~~math
       \psi=\sum_{r\in\mathcal R}r^*\nu,\qquad
       \chi=\sum_{q\in\mathcal P}q^*\psi .
~~~

The mass of $\chi$ is at most $D$ and its cap is $O(W)$. By the same diagonal and off-diagonal estimates as for $\rho$,

~~~math
         \|\chi\|^2\ll X,\qquad
         \|\psi\|^2\ll V^2 A+V^3\xi\ll X/U^2.
~~~

We claim

~~~math
                 \mathcal B(\mu_{NC},\chi)\le-c X/Z^2                \tag{9}
~~~

for an absolute $c>0$. Indeed $`\mathcal B(\mu_G,\chi)\ll\sqrt{XL_G}+W\delta_G=o(X/Z^2)`$ as an upper bound. To lower bound $`\mathcal B(\mu_Q,\chi)`$ we can use $\rho$ at cost at most $Ds\delta$. In $\mathcal B(\rho,\chi)$ the diagonal contributes $`\sum_{q,r}qr A\gg X/Z^2`$.

Here are the off-diagonal details. For the pairs $i\le s,j=qr$ with gcd one, first include all pairs in the sum of $`\mathcal B(\nu_i,\nu_j)`$. Its absolute value is

~~~math
         O\left(\sqrt{(s^2 A+s^3\xi)(s V A+s^3\xi)}\right)
                           =o(X/Z^2).
~~~

Indeed $`\|\nu_{qr}\|^2\le r(A+2q\xi)`$, and all the $qr$ are distinct. The excluded terms have sum bounded **above** by $O(sVA+s^3\xi)$, so removing them preserves the required lower bound.

When the gcd is $q$, write $i=qa$. We have $`a\le s/q<2r`$ for every $r$ and exclude $a=r$. The contribution for this $q$ is

~~~math
   q\left[\mathcal B\left(\sum_{a\le s/q}\nu_a,
                     \sum_{r\in\mathcal R}\nu_r\right)
                         -\sum_{r\in\mathcal R}\|\nu_r\|^2\right].
~~~

Summing the absolute bounds costs
$O(U^2\sqrt{(V^2 A+V^3\xi)(V A+V^3\xi)}+U^2 V(A+V\xi))=o(X/Z^2)$.
Interchanging $U,V$ gives the same conclusion for gcd $r$. There is no other off-diagonal case because $2qr>s$. This proves (9).

## The cyclotomic part

We show $`\mathcal B(\mu_C,\chi)\ge-o(X/Z^2)`$. Apply [the cyclotomic comparison (15)](the-ordinary-rate-at-every-maximizing-input.md#the-remaining-factors-cannot-give-the-required-cancellation) with degree cap $D$ and test $\chi$. For a cyclotomic $J$, the resultant with each $P(X^{qr})$ and the potential bound give $`\mathcal B(\mu_J,\chi)\le d_J s(H+\delta)`$. Use primes $l\in[t^{.16},2t^{.16}]$. For two such primes $l,h$,

~~~math
           \mathcal B(\chi_l,\chi_h)
              \le O(X)\mathbf1_{l=h}+O(t^{.16}s^3\xi).
~~~

Indeed all strides $i=qr$ are coprime to $l,h$. For $g=\gcd(i,j)$ the pair compares pushes of $\nu$ at $lj/g$ and $hi/g$, with weight $g$. These powers are distinct unless $l=h,i=j$, when the prime norm bound applies. Thus the mean of the $`\chi_l`$ has squared norm $O(X(t^{-.16}Z+t^{-.15}))$.

The main pairing in the averaged comparison costs $o(X/Z^2)$ by (7) and Cauchy–Schwarz. The auxiliary cyclotomic products $`C'_l`$ there satisfy $`L_{C'_l}\ll L_C/l`$, giving a cost $`O(\sqrt{X L_C/t^{.16}})=o(X/Z^2)`$. The remaining error is
$`O(t^{.16}Ds(H+\delta)+DL_C/W)=o(X/Z^2)`$ by (6). This proves the claim.

## Factors that are nonfull at the first prime

The pairing with $N$ splits as

~~~math
 \mathcal B(\mu_N,\chi)=
    \sum_{q\in\mathcal P}\mathcal B((\mu_{U_q})_q,\psi)
   +\sum_{q\in\mathcal P}\mathcal B((\mu_{B_q})_q,\psi).             \tag{10}
~~~

We use [powered correlation estimates (2)–(4)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences). Since $`\prod_{q:\,F\ {\mathrm{full}}}q\le d_F\le B`$, we have $`k_F=O(n)`$. Hence

~~~math
  \sum_q L_{B_q}\ll n\sum_{F\mid N} k_F m_F^2 d_F
                   \ll n^2 K D,\qquad
  \sum_q L_{U_q}\ll U L_N+n^2 K D .
~~~

The first estimate uses $`H_N\ll1`$ and the second uses product comparison. Individually $`L_{U_q}\ll L_N+n K D\ll Xt^{.70}`$ for large $t$. The powered images from $`U_q,U_{q'}`$ are disjoint for distinct retained primes. Applying the correlation bound to those pairs, the rotation estimate on the diagonal, and (8), gives

~~~math
 \begin{aligned}
 \left\|\sum_q(\nu_{U_q})_q\right\|^2
   &\ll U L_N+n^2KD+nDK
      +U^3D(K/t+Xt^{.70}/W)+U^2/W
   \\ &\ll U^2X t^{-.01}.
 \end{aligned} \tag{11}
~~~

In fact $n^2KD/X\ll t^{1.215} Z^4$ whereas $U^2=t^{1.24}$. Also $UDK/(tX)\ll t^{-.02}Z^4$. Thus the first sum in (10) is at least $-o(X/Z^2)$ by Cauchy–Schwarz and $`\|\psi\|\ll\sqrt X/U`$. The potential errors cost at most $O(U^2 D X t^{.70}/W)$, since pushing by $q$ multiplies the one-sided potential error by at most $q$.

## Factors that are full at the first prime

We bound the second sum in (10) from below. The estimates exploit **other** primes at which the same factor is full. If there are none, we use the second prime $r$ in the test.

First record that

~~~math
 \begin{aligned}
 \|\psi_a\|^2&\ll X/U^2+aV^3\xi
   &&\text{if }a=p\text{ or }pp'\text{ for distinct primes of the original }q\text{ interval},
 \\ \|\psi_r\|^2&\ll X/U^2 &&(r\in\mathcal R).
 \end{aligned}                                                       \tag{12}
~~~

For the first inequality $a$ is coprime to all $r$ in the test and $`\psi_a=\sum_r r^*\nu_a`$. Powering by $a$ is injective on the roots of $P$, even for $pp'$, by the first bound on $`e_b`$ and $`H/h_B<2`$. Thus the diagonal costs $O(V^2(A+a\xi))$ and the remaining terms $O(aV^3\xi)$. For the second inequality, the exceptional term $r\nu$ has squared norm $O(V^2 A)$, and the rest have squared norm $O(V^2 A+V^4\xi)$. Here $V^4\xi/X\ll (V/U)t^{-.31}/U^2$. In particular (12) gives

~~~math
           \|\psi_p\|\ll\sqrt X/U,\qquad
           \|\psi_{pp'}\|\ll\sqrt X
                    \left(1/U+\sqrt{K t^{-.98}/U}\right).              \tag{13}
~~~

Given $F$ full at $q$ and also a polynomial in $X^{qa}$, write $`F=F_0(X^{qa})`$. Then $`F_0`$ is irreducible of degree $`d_F/(qa)`$, log measure $`H_F\le H_N`$, and

~~~math
 \mathcal B((\mu_F)_q,\psi)
   =q\mathcal B(\mu_{F_0},\psi_a)
   \ge -O\left(\sqrt{U n d_F/a}\,\|\psi_a\|
                  +q D n d_F/(qaW)\right).                          \tag{14}
~~~

Indeed $`L_{F_0}\ll n d_F/(qa)`$ by the multiplicity estimate, and the mass of $`\psi_a`$ is at most $D$. The potential errors in (14), with multiplicities and over all such $q,F$, cost $O(n^2 D^2/W)=o(X/Z^2)$.

We use $`\sum_F m_F\sqrt{n d_F}\ll\sqrt{nKD}`$ by Cauchy–Schwarz. In each of the next three cases we give the total error divided by $X$, omitting the potential errors just bounded.

* For $`k_F=2`$, take $a=p$ the other prime. The cost by (13) is $O(\sqrt{nKD/X}/U)$.
* For $`k_F\ge3`$, take $a=pp'$ for any two other primes. Since $`k_F\ll n`$, the cost by (13) is

~~~math
          O\left(n\sqrt{nKD/X}
             \left(U^{-3/2}+\sqrt K\,t^{-.49}/U\right)\right).
~~~

* For $`k_F=1`$ and $F$ full at some $r\in\mathcal R$, take $a=r$. The cost by (12) is $O(\sqrt{nKD/(XUV)})$.

All three bounds are $o(1/Z^2)$. For the second use $`n\sqrt{nKD/X}\ll n\sqrt K\,t^{.0125}Z^2\ll t^{.775} Z^2`$ from (5)–(6). Here $n\sqrt K=\sqrt{n\cdot nK}\le t^{.7625}$. In the term with $\sqrt K$ use $nK\le t^{1.005}$ directly, giving $O(t^{-.0925}Z^2)$.

## A single full prime

It remains to sum at each retained $q$ the factors $`F=F_0(X^q)`$ with $`k_F=1`$ and nonfull at every $r\in\mathcal R$. Write $`A_q`$ for the product of the $`F_0`$ with their given multiplicities. We have

~~~math
     H_{A_q}/h_B\le t^{.085},\qquad \sum_q d_{A_q}\le D/U,
       \qquad L_{A_q}\ll n d_{A_q} t^{.085}.
~~~

The first bound uses the second prime exclusion, and the second uses disjointness of these lists. No $`F_0`$ is full at an $r$ in the test. For each $r$, any image of the roots of $`A_q`$ under powering by $r$ has at most $`H_{A_q}/h_B`$ preimages counting multiplicity by the bound on $`e_r`$. For distinct $r,r'$ the images are disjoint by the two-prime height bound, since $`t^{.085}<.6V`$.

The [powered correlation bound (2)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) now gives

~~~math
  \left\|\sum_{r\in\mathcal R}(\nu_{A_q})_r\right\|^2
       \ll V n d_{A_q}t^{.085}
            +V^3 d_{A_q}(H_{A_q}+\delta_{A_q})+V^2/W
       \ll V n d_{A_q}t^{.085}                                      \tag{15}
~~~

for $`A_q\ne1`$, since $V^2/t=o(1)$, $`H_{A_q}\ll t^{.085}/t`$ and $`d_{A_q}\le L`$. For $`A_q=1`$ the left side vanishes. Test this sum against $\nu$ and multiply by $q$ to bound $`q\mathcal B(\mu_{A_q},\psi)`$ from below. The summed potential errors are at most $`O(UD\sum_q L_{A_q}/W)=o(X/Z^2)`$. Using $`\sum_q\sqrt{d_{A_q}}\ll\sqrt D`$, the cost divided by $X$ is

~~~math
          O\left(\frac{U\sqrt{A V n D t^{.085}}}X\right)
            =O\left(\sqrt{\frac{nD t^{.085}}{VX}}\right)=o(1/Z^2).
~~~

This exhausts the second sum in (10).

Together (10)–(15) and the cyclotomic estimate contradict (9). This proves $`X<Lt^{-.02}`$ under (2) for large $t$.

## Back to binary counts

We have $`J_P(w)\ll Lt^{-2.02} Z^2`$. For all $l\le L$ the [projected cube estimate](../2026-12-22/recovering-the-ordinary-binary-count-from-the-angular-sum.md#what-the-binary-collision-count-detects) and monotonicity give the log support bound $`lH+J_P(w)+O(d\ln(2L/d))`$ for binary remainders modulo $P$, using the trivial estimate if $`l<d`$. The last error is $O(Lt^{-2.33} Z)$ by (4). Split $P(X^e)$ into $e$ residue lists and use $eL\le2B$. With the volume lower bound this proves (3). The same argument as in [the joint estimate (11)](ordinary-counts-at-shorter-lengths-and-many-powers.md#reading-the-same-word-at-different-powers) now allows its error parameter to be replaced by $t^{-2.02} Z^2$. In particular its relative asymptotic holds when $\sum q\le4t$ and $i/q\le t^{1.01}$, for any collection of distinct ratios $q/i$.

For clarity, (2) fails at most $O(N^{.996})$ times through index $N$ under $`T_n\to\infty`$. Write $`\eta_n=\min(1,(K-1)/t)`$ when $t\ge1$. By [summing log increments](from-the-maximal-stride-to-one-ordinary-sum.md#the-logarithmic-weight) we have $`\sum_{n\le N,\,t\ge1}\eta_n\ll\ln^2(2N)`$. If $K>t^{.67}$ then $`\eta_n\gg t^{-.33}\gg n^{-.99}`$ since $t\ll n^3$. If $K>t^{.485}$ and $nK>t^{1.005}$ then $`\eta_n\gg\min(1,\max(t^{-.515},t^{.005}/n))`$. For $t\le n$ the first term suffices, and for $t>n$ the second gives $`\eta_n\gg n^{-.995}`$. This gives the stated count, with finitely many small $t$ absorbed. By (3)–(4), on the other indices the discrepancy in (1) is $O(K/t+t^{-.01}Z^2)=o(1)$, proving (1).

## An Abel limit at the shortest rows

Set

~~~math
 E_n=\max_{\substack{\text{inputs passing at }t\\B/t^{1.001}\le m\le B}}
                 |t S(x,m)/m-\lambda|,\qquad
             F(z)=(1-z)\sum_{n\ge1}\sqrt{E_n}\,z^n,
~~~

using $`E_n=\lambda`$ for $t=0$. Then failure of uniform exponential growth is equivalent to either limit

~~~math
       \boxed{\displaystyle
          \lim_{z\uparrow1} F(z)=0,\qquad
          \lim_{N\to\infty}\frac1N\sum_{n\le N}\sqrt{E_n}=0 .}        \tag{16}
~~~

In particular there is no truncation of the discrepancy on exceptional indices.

Indeed under failure, (1) controls all but $O(N^{.996})$ indices through $N$. With $`W_n`$ the maximal ordinary log rate at $\lceil B/t\rceil$, monotonicity below that length and concatenation above it give $`E_n\ll1+t^{.001}tW_n`$ for $t\ge1$. By [the weighted bound (1)](from-the-maximal-stride-to-one-ordinary-sum.md#a-test-stated-in-finite-groups), $`\sum_{n\le N}E_n\ll N^{1.003}\ln^2(2N)`$. Thus the exceptional sum of square roots is $O(N^{.9995}\ln(2N))=o(N)$. In the other direction, under uniform growth the discrepancy at $m=B$ alone stays bounded away from zero by [the minimum joint count rule](from-the-maximal-stride-to-one-ordinary-sum.md#a-full-length-count-with-a-specified-tie-rule), or by the zero convention. The Abelian implication follows from summation by parts. For the Tauberian implication take $z=e^{-1/N}$ and use

~~~math
          \frac1N\sum_{n\le N}\sqrt{E_n}
             \le \frac{\exp(1)}{N(1-e^{-1/N})}\,F(e^{-1/N}).
~~~

## A sufficient loss on one input

Write $S=S(x,B)$ and use only indices with $t>0$. Under failure, at the indices satisfying (2), **all** maximizing inputs satisfy

~~~math
       0\le\frac{2S-S(x,2B)}S
                       \ll \frac{Z^2}{t^{1.02}}.                    \tag{17}
~~~

Indeed the original lift at length $2B$ is still exact by the norm bound $`ed\ln(2B)+2BH<\ln p`$, so $S(x,2B)\ge 2BH$ by volume. Apply (3) to $S$. Consequently it suffices to prove the following finite assertion.

> There are constants $c>0$ and $`t_0\ge2`$ such that on a set of indices of positive upper density, either $`t<t_0`$ or **some** input passing at $t$ satisfies
> $`|A_{2B}(x)|\le |A_B(x)|^{2-c/t}`$, where $`A_m(x)`$ is the set of ordinary binary sums of length $m$.

In this statement one may replace $c/t$ by $c/t^{1.01}$. A [simultaneous lower bound](a-simultaneous-lower-bound-on-the-loss-at-every-power.md#two-cutoffs-made-from-finite-counts) reaches a different scale. Its proof of (5)–(9) gives a loss in (17) of at least $(1-o(1))/(t(t-1))$ at one of two cutoffs, and at least $(1-o(1))(\lambda-B^{-1}\ln Y)/(\lambda(t+1))$ at the original cutoff, where $Y$ is the minimum joint count there. For that implication the reduction to the field preserves the length-$`2B`$ partition by the same norm estimate. These lower bounds leave the displayed assertion open.

There is a related test on powers. On at least one passing input, obtained by [removing full substitutions](ordinary-counts-at-shorter-lengths-and-many-powers.md#a-sufficient-inequality-using-just-one-prime-exponent), every prime $q\le4t$ preserves the degree. The joint estimate at $(q,1)$ gives $S(x^q,B)\ge BqH$. Consequently

~~~math
               \max_{q\le4t,\ q\ \mathrm{prime}}
                 \left(1-\frac{S(x^q,B)}{qS}\right)
                         \ll Z^2/t^{1.02}.                           \tag{18}
~~~

Thus in the power test a loss $c/t^{1.01}$ at some prime suffices if it can be forced on **every** maximizing input on the required indices. The distinction between the two input quantifiers matters since a full substitution can already cause loss at a prime dividing its exponent.
