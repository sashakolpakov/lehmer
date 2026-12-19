# The cost of every cyclic Fourier projection of a binary word

Split the positions of the same binary word into residue classes modulo $q$. How many signed values can be represented separately on **every** class? We show that, at the near-minima forced by failure of uniform growth, the logarithmic cost of requiring all classes is twice the cost of using just one, to within a vanishing fraction of the two-block loss. There is no factor $q$ in this answer.

More generally, on taking any set of Fourier modes invariant under changing the primitive root of unity, the number of projected binary tuples determines the number of signed tuples **supported** on those modes. The same comparison applies to the ordinary word and to a list of simultaneous evaluations.

## All residue classes of the ordinary word

Take [the near-minima at the original primes](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. At the multiplier $y$ and width $n$ write $B$ for the set of binary sums of $1,y,\ldots,y^{n-1}$ in the prime field. Put

~~~math
      S_y=\ln|B|,\qquad Q_y=2S_y-\ln|B+y^n B|,\qquad
               \rho_y=S_y/n,\qquad T_y=\ln(1/\rho_y).
~~~

For integers $q\ge2$ and $0\le r<q$ let $B_r$ be the binary sums using just positions congruent to $r$ modulo $q$. Write $D_q=S_y-\ln|B_0|$. The classes can differ in length by one.

**Theorem 1.** For $q\ln T_y=o(T_y)$,

~~~math
 \boxed{\displaystyle
       \ln\left|\bigcap_{r=0}^{q-1}(B_r-B_r)\right|
                           = S_y-2D_q+o(Q_y).}                         \tag{1}
~~~

There is a set $C\subseteq B_0$ of this same log size up to $o(Q_y)$ with $C-C$ in the intersection. In particular the lower bound can be realized with one fixed binary representative on each residue class for each member of $C$, after a fixed translation in each class.

For example, for almost all primes $q$ through any growing cutoff $M$ with $M\ln T_y=o(T_y)$, the intersection has log size $S_y-o(Q_y)$. This also holds for almost every member of any growing pairwise coprime list through this cutoff. We prove this after the general theorem.

## The tests use only prime-field operations

Let $I\subseteq[1,m]$ be a nonempty list of distinct strides, $s=|I|$. Denote by $V_w(I)$ the log number of different tuples of evaluations of one binary polynomial of length $w$ at the $y^i$ for $i\in I$. Put $S_I=V_n(I)$, and assume

~~~math
                 \ln(2m)=o(T_y),\qquad q\ln T_y=o(T_y),\qquad q\ge2.                    \tag{2}
~~~

Given the word $(b_j)_{j=0}^{n-1}$, form the array

~~~math
       X_{r,i}=\sum_{\substack{0\le j\lt n\\j\equiv r\bmod q}}b_j y^{ij}
                    \qquad (r\in\mathbb Z/q,\ i\in I).
~~~

Take $U\subseteq\mathbb Z/q$ invariant under multiplication by the units modulo $q$, equivalently a union of sets of elements of given additive order. The matrix below acts on each column of $X$,

~~~math
       (\Pi_U)_{rt}=\frac1q\sum_{\substack{l\mid q
                                 \\ U\ {\rm contains\ order}\ l}} c_l(r-t),
          \qquad c_l(a)=\sum_{h\mid\gcd(a,l)}h\,\mu(l/h),              \tag{3}
~~~

where $\mu$ is the Möbius function. This includes $c_1(a)=1$. The entries make sense in the original field since $q<p$. Over the complex numbers (3) is the orthogonal projection onto the modes in $U$ by the Ramanujan sum identity. The rational identities $\Pi_U+\Pi_{U^c}=1$ and $\Pi_U^2=\Pi_U$ persist in the prime field. We do not require $q\mid p-1$.

Write $L(U)$ for the log number of different $\Pi_U X$ on binary words, and $K(U)$ for the log number of different arrays $X$ on signed words with digits $-1,0,1$ satisfying $\Pi_{U^c}X=0$. Put $`L_*=L(\mathbb Z/q)`$, $u=|U|$ and

~~~math
       e_l(U)=\frac{\#\{(r,t)\in U^2:\mathop{\mathrm{ord}}(r-t)=l\}}
                      {\varphi(l)} \qquad (l\mid q,\ l>1).
~~~

Here $\varphi$ is Euler's totient. The entire array counts independent words on the residue classes. In particular

~~~math
             L_*=\sum_{r=0}^{q-1}V_{\lceil(n-r)/q\rceil}(qI),
                        \qquad qI=\{qi:i\in I\}.
~~~

**Theorem 2.** Under (2), uniformly in all these choices,

~~~math
 \boxed{\displaystyle
                  K(U)+L(U)=\frac{2u}q L_*+o(sQ_y).}                   \tag{4}
~~~

More precisely there are nonnegative weights $w_l$ for $l>1$ dividing $q$, common to all $U$, such that

~~~math
       L(U)=uS_I-\sum_{l\mid q,\ l>1}w_l e_l(U)+o(sQ_y).              \tag{5}
~~~

For $`U=\{0\}`$ the binary projection is determined by summing over the residue index in each column, so $`L(\{0\})=S_I`$. Its signed arrays are precisely those for which **all the rows of $X$ coincide**. Since $`L_*/q=V_{\lceil n/q\rceil}(qI)+O(1)`$, (4) gives (1) at $`I=\{1\}`$.

## The polynomials for the projections

Use $Q,\rho,T$ for the parameters at the exact minimum, so $Q_y/Q\to1$ and $T_y=T+o(1)$. Let $\beta$ be the unit lifting $y$, $P_i$ the minimal polynomial of $\beta^i$, $d=\deg P_1$ and $H=\ln M(P_1)$. The [degree and measure estimates (4)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width) give

~~~math
  \begin{gathered}
   Q\ll n\rho/j,\qquad \rho\gg(\ln j/j)^3,\qquad n=2^j,\qquad
              d\ll Q\rho^{1/3}/T,\qquad H\le 2\rho ,
   \\ \deg P_i=d,\qquad \ln M(P_i)=iH\qquad(1\le i\le\rho^{-1}).
  \end{gathered}                                                       \tag{6}
~~~

Put $A=\prod_{i\in I}P_i$, $h=H\sum_{i\in I}i$ and $\zeta=\exp(2\pi i/q)$. Write $A_U$ for the monic polynomial whose roots are all $\zeta^r z$ with $r\in U$ and $A(z)=0$. Its coefficients are rational algebraic integers by the invariance of $U$. All roots are distinct. Within a stride this follows by raising to $q$ and using degree preservation at $qi$. Between strides the $`q`$th powers have minimal polynomials of different log measures. In particular

~~~math
       A_{\{0\}}=A,\quad A_{\mathbb Z/q}=\prod_{i\in I}P_{qi}(X^q),
         \qquad \deg A_U=usd,\quad \ln M(A_U)=uh .
~~~

The projection of a difference of words vanishes exactly when the difference polynomial is divisible by $A_U$. Indeed after clearing $q$ in (3) each relation is an integer combination of readings in a single column. At $\beta$ a nonzero such value on differences of words with digits in $[-1,2]$ has absolute norm with log at most $d\ln(4qn)+nmH<\ln p$ by (2) and (6). Thus the vanishing tests lift in both directions. Over the complex numbers they mean vanishing at all $\zeta^r\beta^i$ with $r\in U$, $i\in I$. Taking all conjugates gives exactly the stated roots since $U$ is invariant. This proves that the *partitions* agree for each alphabet.

## Counts for unions of rotations

We record a general form so that several moduli can be tested together. Let $\Omega$ be any Galois invariant set of $u\ge1$ roots of unity of orders at most $M$, with

~~~math
             \ln(2mM)=o(T),\qquad u\ln T=o(T).
~~~

Write $D$ for the monic polynomial on all $\xi z$ with $\xi\in\Omega$, $A(z)=0$. The list, rotation set and bounds $m,M$ may vary with the selected pair. The same optimizer for $A$ will be used for every rotation set. These roots are distinct by the same argument, raising each pair to the least common multiple of its two rotation orders, at most $M^2$. Use $E_D(w)$ for the log volume of the first $w$ coefficient shifts of $D$ minus $w\ln M(D)$. Write

~~~math
 U_0=\tfrac12\sum_{P_1(z)=0}
     \ln^+\left(\frac{\min(n,1/|\ln|z||)}d\right)
~~~

with $1/0=\infty$. On the circle use the kernel $-\ln|2\sin\pi t|$ in turns and its energy norm $`\|\cdot\|`$. Write $\tau_\xi$ for rotation by $\xi$ and $v$ for the optimizing density of $A$ at $n$ in [the variational formula (6)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides).

**Proposition 3.** For digits $0,1$ or $0,1,2,3$, the log count $S(D)$ of length-$`n`$ remainders modulo $D$ satisfies

~~~math
 \boxed{\begin{aligned}
 S(D)&=nuh+E_D(n)+usU_0+O(usQ\ln T/T),
 \\ E_D(n)&=\tfrac12\left\|\sum_{\xi\in\Omega}\tau_\xi v\right\|^2
                                        +O(usQ\ln T/T).
 \end{aligned}}                                                       \tag{7}
~~~

The absolute errors are $o(sQ)$ even when $u$ grows. We give the details of the error bounds, since the qualitative formula with error $o(usQ)$ alone would be insufficient after subtraction.

### Keeping the size of the error in the volume comparison

For a remainder reading of small log rate $\sigma$ put $T'=\ln(1/\sigma)$. Use its full monic gcd $F$ at threshold $\ln\sqrt2$ and excess $X'$ of the binary log support over $n\ln M(F)$. The [quantitative projected volume formula (8)](controlling-the-joint-excess-on-growing-lists.md#a-quantitative-projected-volume-formula) holds with error

~~~math
                         O(X'\ln T'/T').                              \tag{8}
~~~

Indeed, in that proof use

~~~math
    b_0=\lceil C\ln T'\rceil,\quad \epsilon=\ln T'/T',
       \quad\lambda=\exp(-T'/4),\quad J=\lceil C'/\epsilon\rceil,
~~~

with sufficiently large absolute constants. The [short block estimate (6)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#repeating-a-short-interval-for-a-collision-bound) uses a relative Gaussian exponent $O(e^{-c b_0})\le\epsilon$, and its cost per codimension is $O(\ln(2b_0))$, as detailed in the quantitative formula. Dividing this last bound plus one by $\ln(1/(2\lambda))$ costs $o(\epsilon)$. The first active length is $O(X'/\lambda)$ since $\sigma\le\lambda/96$ eventually. The largest tested length is therefore at most

~~~math
                O(X')\exp(T'/4+J\ln(2b_0))
                         = O(X')\exp((1/4+o(1))T').
~~~

It is below $n$ because $X'\le n\sigma$, and the linear term there is $o(\epsilon X')$. The total increase after subtraction of that term is $O(X')$, giving a window with loss $O(\epsilon X')$ among the $J$ successive windows. These are precisely the parameter requirements of [the two widths and the subsequent projection steps (9)–(15)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#choosing-the-two-widths). The selected codimension is $O(\epsilon X')$, the full one is $O(X'/T')$, and the remaining errors there have absolute constants. This gives (8). The argument for a polynomial remainder uses the free additive group in the power basis and the invertible action of the variable, as in the cited quantitative formula.

### The extra polynomial and the projected volume

Abbreviate $a=us$. First $E_D(2n)\ll aQ$. In fact $E_A(3n)\ll sQ$ by [interleaving the individual powers and adjoining factors](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-extra-factors-at-the-joint-reading), with the harmless constant change in width by subadditivity. Apply the [common-width inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at ambient width $2n+ad$ to the $u$ rotations of $A$. Average over embeddings of the cyclotomic field, so each subtracted log resultant is nonnegative on average and each input volume unchanged. The linear correction is at most $`ad\,uh=o(aQ/T)`$ by (6).

By [the recurrence upper bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) the binary log count for $D$ is at most $nuh+O(aQ)$. Its log rate $\sigma$ thus satisfies $T'\ge(1-o(1))T$. Use [the full gcd estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) as in the joint argument. Write $F=DC$ for the full gcd of this binary reading, $D'$ for the codimension of the optimizing lattice and $k=\deg C$. Then

~~~math
   0\lt X'\ll aQ,\quad \deg F\le D'\ll aQ/T,\quad
   E_F(n)\ll aQ,\quad n\ln M(C)\ll aQ,\quad E_C(n)\ll aQ .
~~~

The last estimate is [the quotient bound (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient). If $C$ had a nontorsion root its binary log count would be $O(aQ)$ by the recurrence upper bound. But $a=j^{o(1)}$ by (6), so $aQ=o(S_y)$. This contradicts [native minimality](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). Hence $C$ is cyclotomic, possibly one.

We need

~~~math
           E_C(n)\ll aQ/T,\qquad E_F(n)=E_D(n)+O(aQ/T).              \tag{9}
~~~

Here are the uniformity details in the [cyclotomic comparison (7)](a-uniform-divisor-law-for-growing-lists-of-powers.md#making-the-cyclotomic-error-uniform). Use the optimizer for $D$ at $\lfloor n/2\rfloor$ in place of the one for the joint polynomial there. The potential error $\delta$ is $O(aQ/n)$. Choose $R=\lceil e^{\sqrt T}(mM+1)^2\rceil$ and the $t$ primes $l\in[R,4R]$. For each, raising all roots of $D$ to $l$ gives the same rotations of $\prod_{i\in I}P_{il}$, since $l>M$ and raising to $l$ permutes $\Omega$. Within a stride the distinctness test works since $4RmM^2\le \rho^{-1}$. Across two primes the powers $il$ and $i'l'$ differ when $l\ne l'$, so the rotated products are coprime by comparing log measures after removing the rotations. The common-width argument above still gives $O(aQ)$ for their excesses since $\ln(4RmM)=o(T)$.

Thus $tR(uh+\delta)=o(1)$ and the squared energy of the sum of the pushed densities is $O(taQ)$. For $k>0$ put $Y=E_C(n)$. The four errors in the lower pairing bound there are

~~~math
       O\left(Rk(uh+\delta)+ad\,Y/n+
                   \sqrt{aQY/t}+\sqrt{aQY/R}\right)=o(aQ/T).
~~~

Indeed $t\gg R/\ln R$, $Y\ll aQ$, and $ad/n$ and $uh+\delta$ are exponentially small in $T$. For the interleaving of the auxiliary cyclotomic polynomials in that argument, $\ln R=o(T)$ and $\ln(n/k)\ge(1-o(1))T$. Adding the optimizer for $C$ at the complementary width costs a further $O(k\delta)$. The [width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) changes the excess of $D$ from half to full width at cost $O(aQ/T)$, including the degree error. We obtain

~~~math
          E_F(n)\ge E_D(n)+\tfrac12 E_C(n)-O(aQ/T)
~~~

by subadditivity for $C$. Testing the fitting multiples of $D$ against the optimum gives $E_F(n)\le E_D(n)+O(aQ/T)$ by [the fitting determinant comparison (14)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial), since both have the same measure and the codimension is $O(aQ/T)$. To pass here from the fitting shift counts $n-\deg F$ and $n-\deg D$ to $n$, use the same width estimate, costing $O(aQ/T)$. This proves (9), immediate when $k=0$.

Now $k\ln(n/k)\ll aQ/T$ by the disjoint block lower bound for a cyclotomic product, with the left side zero when $k=0$. Apply [the projected lattice argument](controlling-the-joint-excess-on-growing-lists.md#projection-and-transfer). In the projection off fitting multiples of $F$, the remaining relations have rank $k$, since the original kernel consists exactly of the fitting multiples of $D$. Reduction modulo them costs $O(D'+k+k\ln(n/k))=O(aQ/T)$ in log volume. The ordinary radial volume estimate has error

~~~math
            O\big((\deg F)(1+\ln(1+O(aQ)/\deg F))\big)
                          =O(aQ\ln T/T).
~~~

The $k$ additional roots cost $O(aQ/T)$. Replacing the common radial denominator $\deg F$ by $d$ and undoing the powers costs $O(k+ad\ln(2am))=O(aQ/T)$ since $d\ll Q\rho^{1/3}/T$. Rotations preserve radial distances. Thus (8) and (9) prove the first line of (7). Digits through three give the same estimate since the projected cells then fit in the cube of side four at extra log cost at most $(\deg F)\ln 4$ over the log determinant plus the projected log volume for side one, by [the cell bound (5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept).

### Rotating just one density

Write $\mu_A$ for the folded root measure in the variational formula. The [potential and component estimates (2)](../2026-12-18/removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md) at width $n$ give

~~~math
     V*(\mu_A-v)=g-\bar g,\qquad g\ge0,\quad
         \bar g=\int g\ll sQ/(nT)
~~~

where $V$ denotes the circle kernel. Put $Z=\sum_{\xi\in\Omega}\tau_\xi v$. The potential of $\mu_D-Z$ is therefore a nonnegative function of integral $u\bar g$ minus $u\bar g$. At width $n$ complete the square against an admissible density for $D$. This gives the upper bound

~~~math
            E_D(n)\le\tfrac12\|Z\|^2+(n+ad)u\bar g .
~~~

At width $un$ the density $Z$ itself is admissible, of mass $ad$ and cap $un+ad$. Hence $`E_D(un)\ge \tfrac12\|Z\|^2-ad\,u\bar g-ad/2`$. The width comparison gives $E_D(un)-E_D(n)\ll aQ(1+\ln u)/T+ad$ since $\ln(n/(ad))\ge (1-o(1))T$. This proves the second line of (7) and finishes Proposition 3.

## A cut identity for the modes

Put $`b_l=-\tfrac12\sum_{\mathop{\mathrm{ord}}\xi=l}\langle v,\tau_\xi v\rangle`$ using the energy pairing, for $l>1$ dividing $q$. The [rotated resultant estimate (3)](../2026-12-18/removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md) gives

~~~math
                 b_l\ge\tfrac12 sd\,\Lambda(l)
                                -sd(h+\bar g)\varphi(l),               \tag{10}
~~~

where $\Lambda$ is the von Mangoldt function. To see why the estimate applies to $A$, each rotated pair of root sets is disjoint by degree preservation at $li$ and by different log measures across strides. In the proof there the product of off-diagonal distances over all primitive rotations is the modulus of a nonzero rational integer by Galois invariance, and the diagonal factors contribute $`sd\,\Lambda(l)`$. These arguments only need a monic integral polynomial with unit constant term and disjointness. The replacement of each folded measure by the optimizer costs at most $sd\bar g$ per rotation.

The number of pairs in $U^2$ with any one fixed difference of order $l$ equals $e_l(U)$ by unit invariance. Expand the square in (7) for the modes of $U$, then use (7) for the single unrotated mode. This gives

~~~math
             L(U)=u S_I-\sum_{l\mid q,\ l>1} b_l e_l(U)
                                       +O(qsQ\ln T/T).
~~~

Take $w_l=b_l+sd(h+\bar g)\varphi(l)$. These numbers are nonnegative by (10), and the total change in the formula is at most $q^2sd(h+\bar g)=o(sQ/T)$ by (6) and (2). This proves (5), including the empty set. In particular the same weights satisfy $`w_l\ge sd\,\Lambda(l)/2`$.

For any nonzero difference in $\mathbb Z/q$, the count of pairs with that difference in the complement equals the count inside $U$ plus $q-2u$. It follows that

~~~math
       e_l(U^c)=q-2u+e_l(U),\qquad e_l(\mathbb Z/q)=q .
~~~

Subtract (5) for the complementary sets to obtain

~~~math
             L(U)-L(U^c)=\frac{2u-q}{q}L_*+o(sQ_y).                  \tag{11}
~~~

There is an elementary comparison with the signed count. In a largest fiber of $\Pi_{U^c}$ on the distinct binary arrays there are at least $`\exp(L_*-L(U^c))`$ arrays. Subtract one fixed array in the fiber to get this many signed arrays supported on $U$. Conversely add all the signed arrays supported on $U$ to one binary array for each distinct projection on $U^c$. All results are distinct since one recovers the chosen projection first. The digits in these sums are $-1,0,1,2$. Translating all digits by one and applying (7) for the whole mode set gives log count at most $`L_*+o(sQ_y)`$. Thus

~~~math
                     K(U)=L_*-L(U^c)+o(sQ_y).
~~~

Together with (11) this proves (4). For $`U=\{0\}`$ the arrays in the binary fiber differ by constant rows. Their first rows are all distinct, and on each other row they have one common translation relative to the first row. At $`I=\{1\}`$ take these first entries for $C$. The difference of any two arrays lies in the signed set used in (1), proving the assertion about $C$.

## Reading the cost from ordinary dilations

Let $B(I)=2V_n(I)-V_{2n}(I)$ in this section. We claim

~~~math
               S_I-L_*/q=B(I)-B(qI)+o(sQ_y).                          \tag{12}
~~~

Indeed put $A'=\prod_{i\in I}P_{qi}$. The polynomial of the full set of modes is $A'(X^q)$. Its first $n$ shifts split into $q$ orthogonal sets according to the residue of the shift. The resulting excess divided by $q$ is the average of $E_{A'}(\lfloor n/q\rfloor)$ and $E_{A'}(\lceil n/q\rceil)$ with the appropriate proportions. Both equal $E_{A'}(n)+O(sQ\ln T/T)$ by the width estimate, since $E_{A'}(n)\ll sQ$ and $\ln(n/(qsd))\ge(1-o(1))T$. Hence (7) gives

~~~math
           L_*/q=nh+E_{A'}(n)+sU_0+o(sQ).
~~~

By [the two-width formula (6)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width), $B(qI)=E_{A'}(n)+sU_0+o(sQ)$ and $S_I=nh+B(I)+o(sQ)$, proving (12).

For each common choice of $I$ (allowed to vary with $j$), take any growing list $\mathcal D$ of pairwise coprime integers $q\ge2$ satisfying (2) at the maximum. By [the coprime dilation estimate (13)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#a-divisor-sum-along-every-family-of-dilations), the mean of $|B(I)-B(qI)|$ over this list is $o(sQ_y)$. The estimate applies by taking the cutoff there equal to the maximum here. Thus, outside a vanishing fraction of the list, the signed intersection on all classes has log size $S_I-o(sQ_y)$. At $`I=\{1\}`$ this proves the final assertion of Theorem 1.
