# The cost of a first defect in a finite character

The [interior recurrence](decoding-binary-rank-at-the-cancellation-transition.md#an-interior-recurrence-at-every-bounded-multiple-of-reciprocal-log-measure) holds on a growing range of energies. A first incorrect prediction gives a triangular **integer** matrix, so the nuclear norm of a matrix of real turns must be large. A tapered Fourier test charges its full logarithmic cost with no periodicity assumption. Allowing a common rotation gives a bound on exponential sums in absolute value.

## The prime cycle

Let $\beta$ be a nontorsion algebraic unit with minimal polynomial $P$, degree $d$ and $H=\ln M(P)\to0$. Use any prime $p$ and any root $x$ modulo $p$ of $P$. There is no order condition. Put

~~~math
   A=d\ln(3d),\qquad
   U(n)=nH+\frac12\sum_{P(z)=0}\ln\min(n,1/|\ln|z||),
~~~

where the minimum is $n$ at unit-circle roots. For Haar probability on the characters of the additive group $\mathbb Z[\beta]$ set

~~~math
   \mathcal P(t)=\lim_{q\to\infty}\frac1q\ln
     \mathbb E_\chi\exp\left(t\sum_{j=0}^{q-1}\Re\chi(\beta^j)\right).
~~~

We use the [pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) $\mathcal P(H)=o(H)$, and the parameters

~~~math
       \omega=\frac{\mathcal P(H)}H
      \quad\text{or, for a Salem number,}\quad
       \omega=H^{2-\delta}
                 \qquad(0\lt\delta\lt1/4\text{ fixed}).
~~~

**Theorem.** Suppose $A=o(\ln p)$ and $s=U(n)-\ln p$ satisfies $s/A\to\infty$. Put $L=\ln(1/(\omega+A/s))$. Then

~~~math
   \boxed{\displaystyle
   H\min_{\xi\ne0\bmod p}\left(n-\left|
              \sum_{j=0}^{n-1}e^{2\pi\mathrm i\xi x^j/p}\right|\right)
            \ge L-\ln L-O(1).}                                        \tag{1}
~~~

Constants in the Salem version may depend on $\delta$. For instance if $s\ge A/H^2$ in that version, the right side can be taken to be $(2-o(1))\ln(1/H)$ by taking $\delta$ arbitrarily small. The [earlier threshold](the-window-for-a-small-frequency-in-a-prime-cycle.md#two-bounds-at-the-same-length) gave divergence beyond this window for every fixed multiple of reciprocal log measure. The hypothesis on $s$ is important. The same earlier threshold supplies small frequencies below the window.

## A logarithmic range for the real recurrence

Write $S$ for the forward shift. Use

~~~math
       D=d+(d\ln d-\ln|\mathop{\mathrm{disc}} P|)_+,\quad
       J_N=D+d\ln(1+NH/d),\qquad
       R=\ln\frac1{\omega+J_N/(NH)}.
~~~

Assume $D=o(NH)$, so $R\to\infty$. For any $n\ge8N$ let $z_i=\psi(\beta^i)$ for one character $\psi$ and $0\le i<n$. Take any fixed unit complex number $\rho$ and put

~~~math
      \Delta=\sum_{i=0}^{n-1}(1-\Re(\bar\rho z_i)).
~~~

Consider the centered turns $t_i$ of $z_{i+1}\bar z_i$. If $\rho=1$ we can also use the centered turns of $z_i$ themselves. In either case $P(S)t$ is integral, and $\sum_i t_i^2\le\Delta/2$. Indeed $`16\|u\|^2\le|e^{2\pi\mathrm i u}-1|^2`$ with distance to the nearest integer, and the sum of squared distances between consecutive phases is at most $8\Delta$.

**Theorem.** There is a constant $C$ such that whenever

~~~math
                          H\Delta\le R-\ln R-C,                         \tag{2}
~~~

the turns satisfy a common exact real recurrence $F(S)t=0$ on every row fitting in $[2N,n-2N)$. Here $F=P Q$ is monic integral with unit ends and

~~~math
                      \deg F\ll D,\qquad \ln M(Q)=o(H).
~~~

One $F$ works for all characters, rotations and lengths $n\ge8N$ at these fixed $\beta,N$. We give the two estimates behind the assertion.

## The pressure with one extra phase

Take Haar $\chi$ and an independent uniform unit complex number $v$. Write $Z_j=v\chi(\beta^j)$ and let

~~~math
             B_N(t)=\mathbb E\exp\left(t\sum_{j=0}^{N-1}\Re Z_j\right).
~~~

Uniformly for $0\le t\le 2H$,

~~~math
            N(t-H)-O(J_N)\le \ln B_N(t)\le N\mathcal P(t).           \tag{3}
~~~

The upper bound follows by Fourier positivity, first dropping the extra condition that the total Fourier index vanish, then using supermultiplicativity. For the lower bound use independent Poisson digits $X_j$ of mean $t/2$ and an independent copy of their reading

~~~math
             Y=\left(\sum_{j\lt N}X_j\beta^j,\sum_{j\lt N}X_j\right).
~~~

The characteristic function of the difference gives $B_N(t)=e^{Nt}\Pr(Y=Y')$. The collision probability is at least the exponential of minus Shannon entropy. The second coordinate has entropy $O(1+\ln(1+NH))=O(J_N)$ by adding independent uniform noise on a unit interval and using the Gaussian entropy bound.

For the first coordinate we use the [block smoothing estimate](a-logarithmic-periodic-energy-bound-for-all-large-fourier-orders.md#the-finite-cost-in-the-pressure-estimate). Explicitly let $V$ be the integral power-coordinate matrix on the $N$ sites, with $G=VV^{\mathsf T}$. Among disjoint blocks of $d$ columns some block $B$ satisfies $\mathop{\mathrm{tr}}(G^{-1}BB^{\mathsf T})\le2d^2/N$ by summing traces. It is unimodular. Add $B$ times a uniform vector on the unit cube. This gives differential entropy equal to the discrete entropy of the first coordinate in the power basis. After applying $G^{-1/2}$, covariance has trace at most $dt/2+d^2/(6N)$. Hence the first entropy is at most

~~~math
   \tfrac12\ln\det G+\tfrac d2\ln\big(2\pi e(t/2+d/(6N))\big)
                       \le NH+O(J_N),
~~~

using the Vandermonde bound $\ln\det G\le 2NH+d\ln N-\ln|\mathop{\mathrm{disc}}P|$. This proves (3). The Poisson choice preserves the linear term $Nt$ exactly.

Tilt by the density in $B_N$ at $t=(1+1/R)H$. We claim that under the tilted law

~~~math
             \frac1N\sum_{j\lt N}(1-\mathbb E_t\Re Z_j)
                        \le b,\qquad b=C_1 R e^{-R} .                \tag{4}
~~~

Indeed take the secant from $H$ to $t$ in (3) and use convexity. For the Salem choice take the secant from $t_0=(1+H)H$ to $t$. The [quadratic pressure estimate (1)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) gives $\mathcal P(t_0)\le t_0-H+O_\delta(H^{3-\delta})$, since $\ln I_0(t_0)\le t_0^2/4<H^2$ for small $H$. Also $R\le (2-\delta)\ln(1/H)$ here, so $t-t_0\ge H/(2R)$ eventually. This gives (4) in both cases.

## A taper that keeps the signal constant

For any integer $N\le a<n-N$ put $u_k=\bar\rho z_{a+k}-1$ for $|k|\le N$. Use $M=\lfloor N/8\rfloor$ and

~~~math
   w_h(k)=(1-|k|/h)_+,\qquad v_k=2w_{2M}(k)-w_M(k),
       \qquad f(y)=\sum_k v_k u_k e^{\mathrm i k y},
       \qquad L_a=\int|f(y)|\,dy ,
~~~

where circle integrals use normalized measure. The taper is one for $|k|\le M$, zero for $|k|\ge2M$, and its Fourier polynomial has integral norm at most three by Fejér positivity.

For any fixed $\eta>0$ we claim

~~~math
               L_a\ge\eta\quad\Longrightarrow\quad
                         H\Delta\ge R-\ln R-O_\eta(1).              \tag{5}
~~~

As in the [translation estimate for periodic orbits](../2026-12-19/the-nuclear-norm-of-phase-translates-at-critical-pressure.md#the-logarithmic-cost-of-translating-a-phase-orbit), put

~~~math
       c_k=v_k\int e^{\mathrm i k y}
                    \frac{\overline{f(y)}}{|f(y)|}\,dy,
~~~

with zero phase at zeros of $f$. The matrices $`T_{ij}=c_{j-i}`$ and $`T'_{ij}=c_{j-i}u_{j-i}`$ on $[0,N)$ have operator norms at most $3$ and $`L_a`$ respectively. Indeed their symbols are convolutions of a function bounded by one with the Fourier polynomial of the taper or with $f$, up to reflection. Apply Parseval and restriction. Also $`\sum_k c_k u_k=L_a`$.

Choose $i$ uniform among the integers in $[N/3,2N/3)$ independently of the tilted character and phase. Write $`X_j=Z_j-1`$. By (4) the second moment of $`(TX)_i`$ is $O(b)$. Translate the character by multiplication with the character $y\mapsto\psi(\beta^{a-i}y)$, and multiply the auxiliary phase coordinate by $\bar\rho$. These are translations on the original product group. They multiply $`Z_j`$ by $`1+u_{j-i}`$. Thus the statistic becomes

~~~math
                     (TX)_i+(T'X)_i+L_a .
~~~

The full support of $`c_{j-i}`$ fits for **each** chosen $i$, giving the exact constant term. The second moment of $`(T'X)_i`$ is $`O(b L_a^2)`$. The event $`|(TX)_i|\ge L_a/2`$ has probability $`O_\eta(b)`$ originally and at least $`1-O_\eta(b)`$ after translation.

The relative entropy of the translated joint law against the original one is at most $t\Delta$. Subtracting the two log densities gives, for each $i$, the expectation

~~~math
       t\sum_{j\lt N}(\mathbb E_t\Re Z_j)
                           (1-\Re(\bar\rho z_{a+j-i}))\le t\Delta
~~~

since inversion symmetry makes the sine means zero. Restricting to the event and its complement bounds the entropy below by $(1-O_\eta(b))\ln(1/b)-O_\eta(1)$. Substituting (4) and $t/H=1+1/R$ proves (5).

## A determinant at the first incorrect prediction

Fix a small absolute $\eta>0$ and take $C$ in (2) large enough to make $L_a<\eta$ at every allowed $a$. The logarithm series of $1+v_k u_k$ converges in the norm given by the integral of the absolute Fourier polynomial, by submultiplicativity. Dividing the series by $2\pi\mathrm i$ gives a sequence of norm at most $-\ln(1-\eta)/(2\pi)$ which equals the centered turn of $\bar\rho z_{a+k}$ on $|k|\le M$. For differences, subtract consecutive terms. There is no ambiguity modulo one since the turns are uniformly small. Thus the entries $t_{a+k}$ on $|k|\le M-1$ agree with a sequence of Fourier integral norm at most $2\eta$. Any $l$ by $h$ matrix of the form $(t_{b+i+j})_{i,j}$ using only this interval has nuclear norm at most

~~~math
                            2\eta\sqrt{lh}.                            \tag{6}
~~~

Indeed Fourier inversion writes the matrix as an integral of rank-one matrices with vector lengths $\sqrt l,\sqrt h$ against a density of integral norm at most $2\eta$.

Set $w=\lfloor N/(100 R)\rfloor$. We have $D=o(wH)$ since $D/(NH)\le e^{-R}$. In the desired interior there is a length-$`w`$ interval of energy at most $1/(10H)$, by taking disjoint intervals and using $\sum_i t_i^2\le R/(2H)$. The [determinant theorem (2)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#statement) at width $w$ supplies the same monic recurrence $F=P Q$ with unit constant term for every such interval, with degree $f\ll D$ and $\ln M(Q)=o(H)$. Take $F$ to be the least common multiple of $P$ and the minimal rational annihilators of all these exact extensions, as in that proof. For $l=\lfloor w/4\rfloor$ let $V$ have as columns the coefficient vectors of the first $l$ shifts of $F$ in width $h=l+f$. Then

~~~math
                       \ln\sqrt{\det(V^{\mathsf T}V)}=o(l).           \tag{7}
~~~

Indeed [comparison (3)–(4)](the-determinant-cost-of-extra-modes-in-a-finite-character.md#comparing-the-two-determinants) bounds the left side by

~~~math
       hH+\tfrac12(d\ln h-\ln|\mathop{\mathrm{disc}}P|)
                      +\tfrac12(f-d)\ln(1+1/(10H)).
~~~

The comparison uses only the first $f$ offsets of width $h$, which fit since $h+f\le w$. All terms together are $o(l)$ because $D=o(wH)$, $d\ln(h/d)=o(h)$ and $H\ln(1/H)=o(1)$.

Extend the solution from the chosen interval until the first mismatch on either side, if there is one inside $[2N,n-2N)$. The rows $U_j=(F(S)t)_j$ are integral. The mismatch gives some $U_a\ne0$ with at least $w-f$ consecutive zeros on the side from which we extended, by the unit ends of $F$. Form the matrix

~~~math
     B_{ij}=t_{a-l+1+i+j},\qquad 0\le i\lt l,\quad 0\le j\lt h .
~~~

Its indices all lie in the plateau in (6) about $a$, since $l+f=o(N)$ and $a$ is in the interior. But $BV$ has entries $U_{a-l+1+i+j}$ for $0\le i,j<l$. It is triangular after reversing columns, with diagonal $U_a$, so $|\det(BV)|\ge1$. Orthogonalizing $V$ and bounding the product of singular values by their mean to the power $l$ gives

~~~math
       1\le|\det(BV)|\le
              \sqrt{\det(V^{\mathsf T}V)}
                        \left(\frac{\|B\|_*}{l}\right)^l ,
~~~

where $`\|B\|_*`$ is the nuclear norm. By (7) this forces $`\|B\|_*\ge(1-o(1))l`$, contradicting (6) for small $\eta$ since $h/l\to1$. This proves the recurrence assertion.

## Excluding a nonzero prime frequency

Take the hypotheses of (1). Then $nH/A\to\infty$. Indeed the [degree bound](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows) gives $\ln(1/H)=O(\ln(3d))$. If $nH=O(A)$ we would have $d\ln n=O(A)$ and $U(n)=O(A)$, impossible. Hence $d\ln n=o(nH)$ and $s\le(1+o(1))nH$. Choose

~~~math
                        N=\lfloor s/(100H)\rfloor .
~~~

We have $n\ge8N$ eventually, $D=o(NH)$ and $R\ge L-O(1)$. For the last assertion note $\omega\gg H^2$ in both versions, since the constant Fourier terms give $\mathcal P(H)\ge\ln I_0(H)\gg H^2$. Thus

~~~math
       d\ln(1+s/d)\le d\ln(1/\omega)+\omega s\ll A+\omega s .
~~~

Consequently $J_N/(NH)\ll A/s+\omega$. We also have $R=O(\ln(3d))$.

Take a nonzero frequency with $z_j=e^{2\pi\mathrm i\xi x^j/p}$, and choose $\rho$ in the direction of its sum, arbitrary if zero. If $H\Delta\le L-\ln L-C'$ for a sufficiently large constant $C'$, then (2) holds. It follows that the centered turns $t_j$ at frequency $\xi'=(x-1)\xi$ satisfy the real recurrence throughout $[2N,n-2N)$. Here $\xi'\ne0$ since $0<|P(1)|\le2^d e^H<p$ eventually.

We use a short multiple to isolate the $P$ part of the extension. Choose $b\to\infty$ slowly enough that

~~~math
       b\le d,\qquad bA=o(\ln p),\qquad bA L=o(s),
                \qquad W=\lceil bA/H\rceil .
~~~

This is possible since $L\le\ln(s/A)$ and $s/A\to\infty$. Among the disjoint length-$`W`$ intervals in the interior, one has energy at most $1/(10H)$ by $\sum_j t_j^2\le L/(2H)$ and $WL=o(n)$. The [short multiple construction (4)](the-window-for-a-small-frequency-in-a-prime-cycle.md#one-small-multiple-acting-on-every-interval) at width $W$ gives an integer polynomial

~~~math
       G=P R_1,\qquad P\nmid R_1,\qquad
       g=\deg G\le W/2,\qquad B=\|G\|_1\le W^{O(1)},
~~~

annihilating the real extension from that short interval. To check its scope, the construction uses only $b\le d$, $b\to\infty$ and the common recurrence for all energy-$`1/(10H)`$ words of width $W$. Its polynomial is a multiple of this recurrence. That recurrence and $F$ here both have degree $O(A)=o(W)$, so their two extensions coincide. Indeed the difference is annihilated by their product and has $W$ consecutive zeros. Thus $G$ annihilates the extension on the entire interior.

We recall the [amplitude and norm argument](the-window-for-a-small-frequency-in-a-prime-cycle.md#a-norm-bounded-from-the-two-ends) to track the error. On the bilateral extension $R_1(S)t$ is a rational solution of $P$, hence equals $\mathop{\mathrm{Tr}}(c\beta^j)$ for a field element $c$ by the trace pairing. Its values modulo one equal $\xi'R_1(x)x^j/p$ on the fitting rows, hence everywhere by propagation. At each root $z$ of $P$, division of $G$ by $X-z$ starting at the appropriate end bounds every quotient coefficient by $B$. Evaluating this quotient at $z$ gives $|P'(z)R_1(z)|\le gB\max(1,|z|)^g$. Thus

~~~math
       0\le\ln|\mathop{\mathrm{Norm}}R_1(\beta)|
              \le gH+d\ln(gB)=O(bA)=o(\ln p) .
~~~

Here $\ln W=O(\ln(3d))$. Therefore $R_1(x)\ne0\bmod p$ and $c\ne0$. Multiplication by $P'(\beta)c$ carries the index-$`p`$ kernel of reduction into $\mathbb Z[\beta]$. Indeed for each kernel element $a$ the congruences give integral traces of $ca\beta^j$, and applying $P(X)/(X-\beta)$ to the first $d$ traces isolates $P'(\beta)ca$. Taking covolumes gives

~~~math
                   |\mathop{\mathrm{Norm}}(P'(\beta)c)|\ge1/p .
~~~

For the reverse bound the conjugate $c_z$ satisfies $P'(z)c_z z^i=(G(X)/(X-z))(S)t_i$. Hence

~~~math
          |P'(z)c_z|^2\sum_{i=2N}^{n-2N-g}|z|^{2i}
                         \le (gB)^2 L/(2H).
~~~

The sum on the left is at least an absolute constant times

~~~math
      \min(n,1/a_z)\max(1,|z|)^{2n}
                            e^{-2(2N+g)a_z},\qquad a_z=|\ln|z||,
~~~

by summing from the larger end, since the interval has at least $n/2$ indices. Multiply over the roots and use $\sum_z a_z=2H$ and $d\ln(gB\sqrt{L/H})=O(A)$. This yields

~~~math
       -\ln p\le\ln|\mathop{\mathrm{Norm}}(P'(\beta)c)|
                    \le -U(n)+(4N+2g)H+O(A).
~~~

It would follow that $s\le s/25+o(s)$, a contradiction. This proves (1).

## A bound on the number of possible defect locations

Use the same prime hypotheses $H\to0$ and $A=o(\ln p)$, now with **no restriction on the width** $n$. Put

~~~math
     \Omega=\ln(1/\omega),\qquad T=\Omega-\ln\Omega-C_2,\qquad
     V=Hr,\qquad k=\lfloor V/T\rfloor ,
~~~

where $C_2$ is a sufficiently large constant. For any $1\le r\le n$ write

~~~math
       N_n(r)=\#\left\{\xi\bmod p:\left|
                     \sum_{j=0}^{n-1}e^{2\pi\mathrm i\xi x^j/p}\right|
                                                \ge n-r\right\}.
~~~

Then

~~~math
   \boxed{\begin{aligned}
      (\ln p-U(n))_+-O(A)&\le\ln N_n(r)
       \\ &\le(\ln p-U(n))_+
                   +O(A+V\ln(3d))+k\ln(en/k).
   \end{aligned}}                                                     \tag{8}
~~~

The last term is zero at $k=0$. In particular the error is $O(A)$ up to $r=T/H$, including equality since the intervals selected below have strict excess. This extends the [fixed multiple range](the-window-for-a-small-frequency-in-a-prime-cycle.md#counting-the-near-maximal-exponential-sums) to a multiple tending to infinity. For large $V$, (8) saves a factor of order $\Omega$ on the location term of the [earlier estimate for sparse corrections](recording-the-integer-carries-of-a-random-frequency.md#frequencies-at-every-energy-scale). When $\ln(en/V)$ is small compared with $\ln(3d)$ the earlier estimate can be better.

For the lower bound use the ellipsoid at tolerance one in the fixed multiple range. For the upper bound take $N=\lceil A/(H\omega)\rceil$. Then $\ln N=O(\ln(3d))$ and $J_N/(NH)\ll\omega$. Thus $R$ in (2) is at least $\Omega-O(1)$, so on every interval of length $8N$ with $H\Delta\le T$ the centered first differences obey the same recurrence in its middle $4N$ positions. By the small Fourier norm in the proof of (6), each of these middle turns has modulus less than $1/4$.

For each counted frequency fix one maximizing direction $\rho$ and keep it the same on every interval. Select a maximal disjoint family of length-$`8N`$ intervals with $H\Delta>T$, using $\Delta$ on the corresponding interval. Since the total cost is at most $V$, there are at most $k$ intervals and strictly fewer than $V/T$ if at least one is selected. Recording their start positions costs at most $k\ln(en/k)$ in the logarithm by the binomial sum bound.

Use the [adaptive carry record (1)](recording-the-integer-carries-of-a-random-frequency.md#a-sparse-record-for-each-individual-word) on the centered differences $t_j$ at frequency $(x-1)\xi$, a word of length $n-1$. We recall the properties used here. Its lifts $y_j\equiv t_j\bmod1$ satisfy $|y_j|\le3|t_j|$ and agree with $t_j$ whenever $|t_j|<1/4$. The initial record of cost $O(A)$ gives the carries of $P(S)y$ through the initial width $W=\lceil A/H\rceil$ or the whole word if shorter. Thereafter an integer correction $Z_j$ and the previous carries determine the next carry ending at $j$. In the [construction by weighted prediction](recording-the-integer-carries-of-a-random-frequency.md#choosing-the-lifts-and-charging-a-correction), the lifting boxes at each step depend only on earlier carries and boxes. Thus the decoder can continue also when the next carry is provided directly. We have

~~~math
                  \sum_j Z_j^2\ll H\sum_i t_i^2\ll V .
~~~

Mark the first and last $8N$ positions and enlarge each selected interval by $8N$ on either side, marking those sites as well. There are at most $O(N(1+k))$ marked sites. At any unmarked $j$, the interval $[j-4N,j+4N)$ is disjoint from the selection, so it has $H\Delta\le T$ by maximality. The $f+1$ sites ending at $j$ lie within its middle, where $y=t$ and $F(S)y=0$ on fitting rows. In particular the next $P$ carry is predicted **exactly** from the preceding carries using $Q(S)P(S)y=0$ and monicity of $Q$. This includes $Q=1$, when the carry is zero. No correction needs to be stored at this site.

The marked corrections have log count $O(1+V\ln(3d))$. Indeed compare their count with the sum of $\exp(-a\sum Z_j^2)$ using $a=\ln(eN)$. The log cost is at most $O(a V+N(1+k)e^{-a})$, as required. This and the initial record give the two error terms on the right of (8).

For each fixed record the lifts are in an affine space of dimension at most $d$ since all carries are known. They have norm at most $3\sqrt r$ and admit a cover by at most $(1+12\sqrt r)^d$ balls of radius $1/2$ with centers among the lifts, by disjoint balls of radius $1/4$ around a maximal separated set. The log count of these balls is $O(A+V)$ since $\ln(1/H)=O(\ln(3d))$ and $\ln(1+V/d)\le V/d$. Within one such ball subtract the label of any one frequency from all labels. The resulting differences multiplied by $x-1$ are distinct, since $x\ne1$, and have squared centered energy at most one on $n-1$ sites. The [fixed energy count (10)](the-window-for-a-small-frequency-in-a-prime-cycle.md#counting-the-near-maximal-exponential-sums) bounds their log number by $(\ln p-U(n-1))_++O(A)$. Finally $U(n)-U(n-1)=O(d)$ for $n\ge2$, and $n=1$ is trivial. This proves (8).

The logarithmic range increases the energies at which an interior defect would rule out a small-measure sequence. Constructing such a defect for every candidate remains open. The leading count in (8) still allows decay at rate $H$ per site, whereas uniform exponential growth of ordinary binary sums needs a positive absolute rate.
