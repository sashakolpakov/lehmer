# Localizing the gap cost for short delays

## The loss on the ordinary set and on its overlap

Use the [winning input and the two counts](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-two-counts-separately). At an $n^3$-bit prime take a multiplier $x$ of order at least $n^3$ minimizing the number of binary sums on the first $n$ powers, over all such pairs. Write

~~~math
 \begin{aligned}
     A_v&=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S_v=\ln|A_v|,
        \qquad A=A_n,\quad S=S_n,\quad s=S/n,\quad\ell=\ln(1/s),
     \\ D&=x^{-n}(A-A)\cap(A-A),\qquad b=\ln |D|,\qquad Z=2S-S_{2n},
     \\ J_h&=x^{-n-h}(A-A)\cap(A-A).
 \end{aligned}
~~~

Include zero in both intersections. Insert a binary word of length $h$ between two length-$`n`$ blocks. Let $`K_h`$ be the number of its translates of $x^{-n}A+x^h A$ retained greedily in any order, skipping each translate intersecting one already retained.

For a finite nonempty set $B$ define the largest number of points of $B^2$ on a line of a given nonzero slope and the corresponding log gain by

~~~math
    U_B(y)=\max_z |B\cap(z+yB)|,\qquad
    g_B(y)=\ln\frac{|B+yB|}{|B|}.
~~~

**Theorem.** There are absolute $c,\eta>0$ with the following property. Let $r(v)$ denote the minimum log count per site at length $v$, using its own primes. Assume $n$ sufficiently large, $s$ sufficiently small and $r(8n)>(1-c)s$. For integers $0\le h\le c b/s$ put

~~~math
           \lambda=\frac{S-b}{n},\qquad
           E_h=hs\frac{\ln\ell}{\ell}+s^\eta b.
~~~

Then

~~~math
 \boxed{\begin{aligned}
       \ln K_h&=O(E_h),\qquad \ln |J_h|=b-h\lambda+O(E_h),
       \\ \ln\frac{|B|}{U_B(x^h)}
          &= g_B(x^h)+O(s^\eta b)=h\lambda+O(E_h)
                                  \qquad(B=A,D).
 \end{aligned}}                                                        \tag{1}
~~~

Thus the error is $o(hs)$ as $s\to0$ whenever $s^\eta b=o(hs)$. For example this holds at $h=\lfloor ns^\beta\rfloor$ for $`0<\beta<\eta`$ whenever this delay is in range. The [fixed error](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#an-arbitrary-list-of-delays) $O(b/\ell)$ can exceed the entire quantity $hs$ in this regime. Both estimates hold, so one can take the smaller error.

## Charging one deletion many times

Put

~~~math
              \kappa_n(h)=S_{2n+h}-\ln|A+x^{n+h}A| .
~~~

For an integer $L$ with $1\le L\le n/2$, put $m=n-L$. We claim that

~~~math
        \kappa_n(h)\le
           \frac{\kappa_m(L)}{\lfloor L/h\rfloor}
                +O(s^\eta b)\qquad(1\le h\le L),                      \tag{2}
~~~

using the same input $x$ at the shorter length. This step has no hypothesis on later minima.

For nonempty finite sets $X\subseteq V$ and $C$ in an abelian group use

~~~math
               \frac{|V+C|}{|V|}
                  \le \frac{|2V|}{|V|}\frac{|X+C|}{|X|}.
~~~

Indeed choose a nonempty $X'\subseteq X$ minimizing the expansion ratio by $C$, denoted by $a$. The Petridis argument gives $`|X'+V+C|\le a|X'+V|`$. To see this, adjoin the translates $X'+v$ one at a time. If a subset $Q+v$ of this translate consists of all its old points, $Q+v+C$ was also already present after adding $C$. The gain there is at most $`|X'+C|-|Q+C|\le a(|X'|-|Q|)`$. Sum over translates and use $X'+V\subseteq 2V$ to obtain the inequality.

In the interval $[-m,L+m)$ remove $\lfloor L/h\rfloor$ disjoint blocks of length $h$ inside $[0,L)$ one by one. Immediately after each deletion let $X$ be the binary support of the remaining sites and $C$ that of the block just deleted. The current sites to either side of this block occupy intervals of length at most $m+L=n$. Thus $X\subseteq V$ for the binary support on the two full length-$`n`$ sides of this block. The ratio $`|V+C|/|V|`$ is $`e^{\kappa_n(h)}`$ by translation of exponents. By the [two-summand covering bound](a-greedy-code-and-the-zero-paths-at-one-cut.md#proof-by-disjoint-translates) and the [ordinary estimate (5)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition), $`\ln(|2V|/|V|)\ll s^\eta b`$. Each deletion therefore loses at least $`\kappa_n(h)-O(s^\eta b)`$ in log cardinality. Deleting the entire interval $[0,L)$ loses $`\kappa_m(L)`$, proving (2).

## A longer deletion at the same input

Take $L=\lfloor b/(4s)\rfloor$ and $m=n-L$. We prove under the rate hypothesis that

~~~math
                       \kappa_m(L)\ll b\frac{\ln\ell}{\ell}.           \tag{3}
~~~

This shorter length need not minimize the ordinary count. We work in the [algebraic lift of the winning binary reading](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) of minimal polynomial $P$. Binary partitions through $4n$ agree by the [norm test](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition).

Write $`F_v`$ for the weighted gcd at price $\ln\sqrt2$ in the scalar kernel and $`H_R`$ for the log Mahler measure of a monic divisor $R$ of such a gcd. Put $`H=H_{F_n}`$. The [slope comparison (6)–(7)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#separating-the-two-counts) gives

~~~math
      Z=b+O(s^\eta b),\qquad S-nH=b+O(b/\ell),\qquad
      S_v=S+(v-n)H+O(b/\ell)\quad(n\le v\le4n),                        \tag{4}
~~~

and $`H_{F_v}=H`$ throughout this range. By decreasing $c$, the ratio $b/S$ is as small as needed since $Z\le 2n(s-r(2n))$ and $r(2n)\ge r(8n)$. Thus $m\ge n/2$ and $m\ge C(S-nH)/s$ for the [backward assertion (11)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#disappearance-forces-a-fixed-drop-in-two-doublings). In particular $`H_{F_m}=H`$.

Write $`k_m`$ for the codimension and $`X_m=S_m-mH_{G_m}`$ for the excess of the ordinary optimizer, with gcd $`G_m`$, at width $m$ and the same price. For a polynomial $R$ use $`Z_R(v)`$ for the volume of the remainder zonotope in $v$ positions and $`E_R(t)`$ for the log covolume of its first $t$ shifts minus $`tH_R`$. We will use

~~~math
   S_m\le mH+O(b),\qquad
   k_m\ll b/\ell,\qquad X_m\ll b,\qquad
   E_{F_m}(m-\deg F_m)\ll b.                                         \tag{5}
~~~

Indeed $`E_{F_n}(n)\ll b`$ by the [radial estimates (6)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum) and concavity. The [recurrence volume bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) applied at $`F_n`$ gives the first assertion. Since $`F_m\mid G_m`$, $`X_m\le S_m-mH`$. Hence the [native codimension estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $`k_m\ll X_m/\ell`$ as $`S_m/m\le2s`$. By the [weighted divisor comparison (6), (8)](a-submodular-formula-for-all-alphabets.md#all-shifts-of-the-gcd-at-the-original-width), $`\ln Z_{F_m}(m)=S_m+O(k_m+s^{1/48}X_m)`$. Its log volume dominates the log shift covolume by the complementary Gram identity and the fact that an orthogonal projection of the unit cube has volume at least one. This proves (5). Also $b$ tends to infinity since the ordinary codimension at $n$ is between one and $O(s^\eta b)$.

For **every** monic divisor $`R\mid F_m`$ with a nontorsion root we claim

~~~math
                \ln Z_R(m)\ge S-LH-O(b(\ln\ell)/\ell).                 \tag{6}
~~~

First $`S\le\ln Z_R(n)+O(k_m)`$ since one nontorsion root is a trial at the original length. The distinct readings give distinct integer remainders and translating their initial unit cells fits them inside a translate of twice the zonotope. To compare widths, the [volume increment (4)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#changing-the-length) gives

~~~math
          \ln Z_{F_m}(n)-\ln Z_{F_m}(m)
                      \le LH+O(b(\ln\ell)/\ell).
~~~

Indeed $`\deg F_m\le k_m`$, $`\ln(m/k_m)\gg\ell`$ and $`k_m\ln(2+b/k_m)\ll b(\ln\ell)/\ell`$. Project from the remainders for $`F_m`$ onto those for $R$. The volume of the central section in the kernel does not decrease with width. Splitting the two volumes into projected body and central section costs $`O(k_m)`$ in logarithms, by the [convex body estimate before (5)](what-can-happen-to-a-greedy-code-at-an-exceptional-length.md#volumes-on-every-divisor-of-the-fitted-polynomial). Therefore the increment for $R$ is at most the same upper bound up to $`O(k_m)`$, proving (6).

Use now the [weighted pair argument (4)–(5)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#the-cost-of-the-pair-kernel) at width $m$ and separation $q=m+L=n$. The argument through its projection inequality applies to any nontorsion unit of small rate and costs $`O(k_m+s^{1/48}X_m)`$, including padding. Take the consecutive equality there at width $`w\in[m,m+2k_m]`$. Since $`k_m=o(L)`$ we have $w\le q$. The common projection polynomial is divisible by $P$ and divides $`F_m`$. It contributes at least the lower bound in (6) since $w\ge m$. If the single-channel polynomial has a nontorsion root, it contributes the same lower bound. Otherwise the graph contributes at least $`qH_{F_{w+q}}=nH`$, since $n\le w+q\le4n$. As $S-LH\ge nH$ by (4) and $LH\le b/4$, in either case

~~~math
             \ln|A_m+x^n A_m|\ge S+(n-L)H-O(b(\ln\ell)/\ell).
~~~

The full word has length $2m+L=2n-L$. Comparing with (4) proves (3).

## The two line counts

The [packing and zero-path bounds](a-greedy-code-and-the-zero-paths-at-one-cut.md#proof-by-disjoint-translates) give

~~~math
       \ln K_h=\kappa_n(h)+O(s^\eta b),\qquad
       \ln|J_h|=2S-S_{2n+h}+\kappa_n(h)+O(s^\eta b).
~~~

Since $L\asymp b/s$, (2)–(3) imply $`\kappa_n(h)\ll E_h`$ throughout (1), also for $h=0$ directly.

For $v=n,2n$ and $0\le h\le n$ we use

~~~math
        S_{v+h}-S_v=hH+O\big(hb/(n\ell)+s^\eta b\big).                \tag{7}
~~~

The upper bound for $v=n$ is the [short increment comparison (6)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum). The [approximate chord inequality](a-greedy-code-and-the-zero-paths-at-one-cut.md#a-slope-away-from-the-exceptional-lengths) gives the lower bound for both choices of $v$ on $[v,2v]$ and the upper bound for $v=2n$ on $[n,2n+h]$ at $2n$. In each case use (4) only for slopes over length at least $n$. Explicitly the lower slope is $`(S_{2v}-S_v)/v`$ and the upper one at $2n$ is $`(S_{2n}-S)/n`$, with additive chord errors $O(s^\eta b)$. This proves (7), and hence both estimates for $`K_h,J_h`$ in (1) since $H=\lambda+O(b/(n\ell))$.

For either $B=A,D$, central symmetry and averaging give

~~~math
   \frac{|B|^2}{|B+yB|}\le U_B(y)\le\frac{|2B|^2}{|B+yB|}.
~~~

For the upper bound add a largest fiber of addition to a choice of representatives for the outputs, recovering the output by subtracting the fixed sum. Both doubling losses are $O(s^\eta b)$ by the [ordinary and overlap bounds (5)–(7)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). For $A$, the set $A+x^hA$ contains $`A_{n+h}`$ and is contained in $`2A_{n+h}`$. Thus (7) and the same doubling estimates give (1).

For $D$, subtract a fixed pair in a largest fiber from all the pairs. The second-coordinate differences are distinct members of

~~~math
        x^{-n-h}(2A-2A)\cap(2A-2A).
~~~

This intersection has size at most $`|5A|^2/|A+x^{n+h}A|`$ by adding the opposite shifted differences to one representative for each output of $A+x^{n+h}A$. Thus

~~~math
               \ln U_D(x^h)\le 2S-S_{2n+h}+\kappa_n(h)+O(s^\eta b).
~~~

In the other direction the [two-interval injection in the proof of (9)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#an-arbitrary-list-of-delays) gives

~~~math
             \ln |D+x^hD|\le2\ln|5A_{n+h}|-S_{2n+h}.
~~~

Indeed each member has signed representatives with coefficients bounded by two on each of $[-n,h)$ and $[0,n+h)$. Add and subtract these representatives from one decomposition per full output, allocating the common positions only once. Together with (4), (7) and the doubling bounds, these two inequalities give (1).
