# The first binary prefix at three halves of the final rate

## A prediction from two ordinary counts

At $n=2^j$ use primes $p$ of bit length $n$ and multipliers $x$ of order at least $n$. Write

~~~math
       S_m=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i\bmod p:
                        \epsilon_i\in\{0,1\}\right\},
       \qquad F_m=\ln |S_m|.
~~~

Choose any pair minimizing $|S_n|$. Keep this same pair for every other count. Put

~~~math
        s=F_n/n,\qquad
        w=\min\{1\le m\le n:2nF_m\le 3mF_n\}.
~~~

The test for $w$ is an integer comparison $|S_m|^{2n}\le |S_n|^{3m}$. There are no auxiliary digit boxes, filters on collisions or weights on the distinct values.

**Theorem.** Suppose uniform exponential growth fails. Then outside a set of indices $j$ of natural density zero, simultaneously for every choice at ties,

~~~math
 \boxed{\displaystyle
      w\longrightarrow\infty,\qquad w=o(n),\qquad
      \frac{\ln |S_{\lfloor aw\rfloor}|}{\ln |S_w|}
                       \longrightarrow\frac{2a+1}{3}
                          \quad (a\ge1/2).}                           \tag{1}
~~~

The limit is uniform on compact subintervals of the indicated half-line. The same limit holds with the negative log of the largest atom of the fair binary sum in the numerator, hence also for Shannon entropy and every nonnegative Rényi order. In particular

~~~math
 \boxed{\begin{aligned}
             |S_{2w}|&=|S_w|^{5/3+o(1)},
     \\ \max_z |S_w\cap(z-x^w S_w)|
        &=|S_w|^{1/3+o(1)},
     \\ |(S_w-S_w)\cap x^w(S_w-S_w)|
        &=|S_w|^{1/3+o(1)}.
 \end{aligned}}                                                       \tag{2}
~~~

In fact $|S_w+S_w|=|S_w|^{1+o(1)}$. The large second block costs two thirds of the first block in the logarithm even though doubling the digit range costs a vanishing fraction.

Here uniform growth means that for some $c>0$ all sufficiently large primes and all multipliers of order at least the bit length give at least $e^{cn}$ distinct sums at that length. Thus a fixed discrepancy from $5/3$ at the selected prefix on a set of **positive upper density** would suffice. A discrepancy at one index, or on an arbitrary sparse subsequence, would not follow through this argument.

## The regular indices

Let $h_N$ be the minimum positive log Mahler measure of algebraic units of degree at most $N$. First we prove (1) and (2) for any sequence, dyadic or otherwise, of eligible pairs with

~~~math
                          s=F_n/n\sim h_n\to0.                         \tag{3}
~~~

Here and below $s$ refers to that pair. In the vanishing case the dyadic minimizers meet (3) outside an exceptional set of density zero. Indeed $h_n\to0$ by the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). Put $b_j=h_{2^j}$ and $t_j=\lceil 7\log_2 j\rceil$. The [full bit length comparison (15) and its proof](../2026-12-19/one-collision-at-the-original-prime-size-on-any-short-progression.md#upper-comparison) give

~~~math
                   b_j\le s\le b_{j-t_j}+O(j^{-6})
~~~

for the minimizing count at all sufficiently large $j$. By the [degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights), $b_j\gg(\ln j/j)^3$. Summing $\ln(b_{j-t_j}/b_j)$ through $J$ gives $O((\ln J)^2)$ since each one-step log drop occurs $O(\ln J)$ times. Exclude the indices where this log ratio exceeds $j^{-1/2}$. Their number through $J$ is $O(\sqrt J(\ln J)^2)$. This exception depends only on the degrees.

## The same lattice cost on the whole interval

Assume (3). Use the [exact lattice profiles (1)–(4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). The cost at threshold $\ln\sqrt2$ divided by $n$ is $O(s)$. We get a nontorsion algebraic unit $\alpha$ reducing to $x$, with minimal polynomial $P$, degree $d<n$ and $H=\ln M(P)=O(s)$. For all $m\le n$ the following costs at $\lambda=\sqrt H$ agree exactly for $z=x,\alpha$,

~~~math
          C(m)=\min_{M\subseteq\Lambda_m(z)}
                 \left(\ln\det M+\lambda(m-\mathop{\mathrm{rank}}M)\right).
~~~

Here $\Lambda_m(z)$ is the integer lattice of relations on the first $m$ powers, with Euclidean coefficient metric. The allowed width in the cited result exceeds $n$ and its allowed threshold tends to infinity. With $A_m$ the negative log peak in the prime cycle, the [low threshold bound (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) gives

~~~math
                F_m\ge A_m\ge(1-o(1))C(m),\qquad
                C(m+1)-C(m)\ge H .                                     \tag{4}
~~~

The increment bound uses [Jensen on the native kernel](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension). Applying this at the last width gives

~~~math
                h_n\le h_d\le H\le(1+o(1))s,\qquad H\sim h_n\sim s .
~~~

All support upper bounds at $\alpha$ also hold at $x$ by monic division. No exact lift of the entire binary partition is required.

For a monic unit polynomial $R$ put $E_R(v)=f_R(v)-v\ln M(R)$, where $f_R(v)$ is the log volume of its first $v$ coefficient shifts. Write $L=\ln(1/H)$ and $X=dH^{-1/3}L$.

## Recovering the excess up to twice the final rate

We claim for any $m\le n$ with $C(m)=O(mH)$ that

~~~math
 \begin{aligned}
             X&=O(mH),
             \\ C(m)&\ge mH+\min\{E_P(m),mH\}-o(mH),
             \\ \ln |S_m^{(b)}|&\le mH+E_P(m)+o(mH)
                                 \quad (b\ge1\text{ fixed}),
 \end{aligned} \tag{5}
~~~

where $S_m^{(b)}$ allows digits from zero through $b$.

First work in the native kernel with $P$ admitting no pure substitution $P_0(T^a)$ for $a>1$. The [equal codimension argument](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#the-binary-peak) gives consecutive widths $i,i+1\le m$ with $i=(1-o(1))m$ at which the minimizing codimensions agree. Indeed the codimensions at all widths through $m$ are $O(m\sqrt H)$ by (4) and the threshold. In the last half they decrease weakly, so the final stretch of strict decreases has length $O(m\sqrt H)$. At $i$ all fitting multiples of one primitive $G$ form the minimizing lattice. It is divisible by $P$ and has degree $D=O(m\sqrt H)$. By Jensen, $H_G=\ln M(G)=O(H)$, so $G$ is monic up to sign and has unit constant coefficient. The [disjoint block bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) and (4) give

~~~math
 \begin{aligned}
     D\ln(1/H)&\ll f_G(i-D)\le C(i)\le C(m)=O(mH),
     \\ C(m)-mH&\ge(\lambda-H)D+(i-D)(H_G-H)+E_G(i-D).
 \end{aligned}                                                        \tag{6}
~~~

The [fourth root bound (2) for a multiple](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives $d^{3/4}m^{1/4}L^{3/4}\ll mH$ at $i-D$ shifts, since $\ln((i-D)/d)\gg L$. This is $X\ll mH$.

If $G$ contains any further nontorsion factor, including another copy of $P$, then $H_G-H\ge h_n\sim H$ because $D<n$. This already gives the second line of (5). Otherwise $G=P C$ with $C$ cyclotomic, allowing multiplicities. In this case

~~~math
                       E_G(i-D)\ge E_P(m)-o(mH).                       \tag{7}
~~~

Here are the scale details for this use of [cyclotomic removal in (2)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#bounding-both-pieces-separately). In the proof through the end of [the averaging step](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#removing-the-cyclotomic-part-in-the-lower-bound) use width $m$ and error scale $Z=mH$ in place of the width and $X$ there. The width comparison following (3) there first gives $E_G(m)=E_G(i-D)+o(Z)$ since $D=O(Z/L)$ and $E_G(i-D)=O(Z)$. The nontorsion part is $P$ alone. Raising its roots to any prime exponent is injective since $H<2h_d$ and pure substitutions are excluded. Distinct powered polynomials are coprime by height. For primes $q$ between $Y=H^{-2/3}L$ and $2Y$ the interleaving and quotient bounds (5)–(6) there have errors $O(qDH)=o(Z)$ and $\ln(m/D)\gg L$. They give

~~~math
             E_P(m)+E_{P_q}(m)+E_C(m)+qE_{J_q}(m)=O(Z).
~~~

The potential error of the optimizer for $P$ is $O(Z/m)=O(H)$. Thus the pushed densities have energies $O(Z)$ and pairings for distinct primes bounded above by $O(dYH)=o(Z)$. Their average has energy $o(Z)$. The cyclotomic quotient has degree $O(qD)$ and its pairing is bounded above by $O(qDH)=o(Z)$. Cauchy–Schwarz against the optimizer for $C$ and separately those for $J_q$ gives the pairing lower bound $-o(Z)$, hence (7). These steps use only $D=O(Z/L)$, $E_G(m)=O(Z)$ and $Z=mH$. In particular $Z$ can be arbitrarily large compared with $X$.

If $P=P_0(T^a)$ with $a$ maximal, the native relation lattice splits orthogonally by residues modulo $a$, with the corresponding kernels for $P_0$. The cost adds exactly. Indeed every component minimizer embeds in the greatest-rank minimizer of the sum by the variational inclusion, and projecting that minimizer onto a component leaves it in the minimizer by the same quotient argument for a contraction. Equivalently one can intersect a trial lattice with the first component and project it onto the rest, which can only decrease the volume product. The component widths differ by at most one, and $d\le C(m)/\lambda=O(m\sqrt H)$ since the codimension is at least $\min(d,m)$. Thus each width is asymptotic to $m/a$. The costs per component are $O(mH/a)$ by monotonicity at the smaller width and the increment upper bound $\lambda$ from padding by zero. For the latter rounding error use $mH/a\gg\sqrt H$ from $a\le d$. Apply the preceding proof at the smaller width with $P_0$ and the same floor $h_n$ on additional nontorsion factors. The measures coincide. The [residue-class identities](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#the-binary-peak) give $E_P(m)\le a(1+o(1))E_{P_0}(\lfloor m/a\rfloor)$. This proves the first two lines of (5) in general.

Finally the [projected cube bound](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#the-binary-peak) uses the projection of $[0,b+1]^m$ for the enlarged alphabet. The log support is at most $mH+E_P(m)+O_b(d\ln(2m/d))$. The last term is $o(mH)$ because $d/m\ll H^{4/3}/L$. This proves (5).
## Locating the first crossing

At $m=n$ equations (3)–(5) imply $E_P(n)=o(nH)$. Hence at $m=\lfloor\epsilon n\rfloor$ for any fixed $0<\epsilon<1$, the projection upper bound and monotonicity of $E_P$ give $F_m\le mH+o(nH)$, using $X=O(nH)$. This proves $w=o(n)$. Since $|S_w|\ge w+1$ by the order condition, $w\to\infty$ and $ws\to\infty$. Minimality and $F_{w-1}\le F_w$ imply

~~~math
                   F_w=(3/2+o(1))wH .
~~~

By (4) we may apply (5) at $w$. Its second line forces $E_P(w)\le(1/2+o(1))wH$ and its third line gives the reverse. We have proved

~~~math
            E_P(w)=(1/2+o(1))wH,\qquad X=O(wH).                       \tag{8}
~~~

For $m=\lfloor aw\rfloor$, $a$ in any fixed compact subinterval of $(0,\infty)$, subadditivity and monotonicity give $F_m=O(mH)$ so (5) applies. The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
         E_P(m)= E_P(w)+o(wH).
~~~

Indeed the smaller width divided by $d$ tends to infinity, $d=o(wH)$ and the excess there is $O(wH)$. At $a\ge1/2$ the minimum in (5) is therefore $(1/2+o(1))wH$. Combining (4)–(5) yields

~~~math
        (a+1/2+o(1))wH
             =A_m\le F_m\le\ln|S_m^{(b)}|
             =(a+1/2+o(1))wH.                                        \tag{9}
~~~

This proves (1), including its endpoint. More generally the same proof works for a first rate $(1+\delta)s$ with any fixed $0<\delta<1$. The limit becomes $(a+\delta)/(1+\delta)$ for $a\ge\delta$.

For the overlaps put $B=S_w$, $U=B+x^w B$ and $I=(B-B)\cap x^w(B-B)$. Averaging over attained totals and then subtracting one fixed representation in a largest fiber gives

~~~math
      \frac{|B|^2}{|U|}
         \le\max_z|B\cap(z-x^w B)|\le |I|
         \le\frac{|B+B-B|^2}{|U|}.
~~~

For the last inequality fix a representation $u=b_u+x^w c_u$ of each $u\in U$. Map $(u,v)\in U\times I$ to $(b_u+v,x^w c_u-v)$. The sum recovers $u$ and then the first coordinate recovers $v$. This is the [common-residue injection](the-common-residues-of-two-consecutive-halves.md#what-is-lost-on-joining-the-two-halves) for ordinary binary digits. The set $B+B-B$ is a translate of $S_w^{(3)}$. Apply (9) with $a=1,2$ to prove (2).

## One Abel value and a Tauberian converse

Let $\mathcal H_m$ be the Shannon entropy of the ordinary sum of $m$ independent fair bits, with $\mathcal H_0=0$. Use the finite polynomial

~~~math
          G(z)=\frac{1}{w\mathcal H_w}
                      \sum_{m=\lfloor w/2\rfloor}^n\mathcal H_m z^m .
~~~

On the same regular indices the following holds with just **one** evaluation at $z=e^{-1/w}$,

~~~math
 \boxed{\displaystyle
       \frac z w G'(z)-G(z)\longrightarrow \frac{4}{3\sqrt e}.}       \tag{10}
~~~

There is a converse independent of the arithmetic. For any sequence of these binary inputs with

~~~math
            w\longrightarrow\infty,\qquad w=o(n),\qquad
            \frac{w\mathcal H_n}{n\mathcal H_w}\to\frac23,            \tag{11}
~~~

equation (10) is equivalent to $\mathcal H_{\lfloor aw\rfloor}/\mathcal H_w\to(2a+1)/3$ for every $a\ge1/2$. In our application (11) follows from (3)–(4) at $n$ and (9) at $w$.

Indeed the increments of $\mathcal H_m$ decrease. Each is the information about the first bit carried by the sum and adding a fresh independent summand contracts information. Thus the linearly interpolated function $f(m/w)=\mathcal H_m/\mathcal H_w$ is nondecreasing and concave with $f(0)=0$, $f(1)=1$. In particular $f(a)\le\max(1,a)$, which supplies the uniform tail bound for the Abelian implication. The sum in (10) converges under the asserted profile to

~~~math
               \int_{1/2}^{\infty}
                      (a-1)e^{-a}\frac{2a+1}{3}\,da
                       =\frac{4}{3\sqrt e}.
~~~

For the reverse implication put $N=n/w$ and $\ell(a)=1+(a-1)(f(N)-1)/(N-1)$. On $0\le a\le N$ concavity gives

~~~math
                     (a-1)(f(a)-\ell(a))\ge0.                         \tag{12}
~~~

This sign is why a single derivative suffices. By (11) the slope of $\ell$ tends to $2/3$, so the same Riemann sum with $\ell$ in place of $f$ tends to the displayed integral. Subtract from (10). The sum of the nonnegative errors from (12), with weights $e^{-m/w}/w$, tends to zero. On each compact subinterval of $(0,\infty)$ the functions $f$ are uniformly Lipschitz by concavity and the bound from the origin. Any discrepancy bounded away from zero at a fixed $a\ge1/2$ other than one would persist on an interval of positive length away from one, contradicting the vanishing sum. At one we have equality. This proves the converse, including the lower endpoint.

The arithmetic argument establishes the profile under (3). The Tauberian argument recovers its entropy version from (10)–(11). It remains open to force a discrepancy in (1), (2) or (10) on sufficiently many indices.

## The correction in the original count at the degree bound

At any sequence of eligible inputs, even without minimization or dyadic lengths, suppose only

~~~math
       \frac{A_n}{n}\left(\frac{\ln n}{\ln\ln n}\right)^3
                              \le \frac94+o(1).                       \tag{13}
~~~

With the same lift as above, we get

~~~math
 \boxed{\begin{aligned}
       F_n&=nH+(1/2+o(1))d\ln d,
       \\ A_n&=nH+(1/2+o(1))d\ln d,
       \\ w&\sim d\ln d/H,
       \\ \ln\max_z |S_l\cap(z-x^l S_l)|&=(1/2+o(1))d\ln d
                       \qquad (w\le l\le n/2).
 \end{aligned}}                                                       \tag{14}
~~~

The difference between the first two counts is small even compared with the second term. The existence of inputs as in (13) is unknown.

To see this put $s'=A_n/n$. The same profile lift applies since the cost at threshold $\ln\sqrt2$ is at most $48ns'$ by the comparison cited above. By (4) we get $h_n\le h_d\le H\le(1+o(1))s'$. The [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) forces $H\sim h_n\sim s'$, $\ln d\sim\ln n$ and $H(\ln d/\ln\ln d)^3\to9/4$. The argument for (5) uses only $H\sim h_n$, the common profile and $C(m)=O(mH)$, so applies at $n$. It gives $E_P(n)=o(nH)$ and $F_n\sim nH$, proving (3).

Now $X\sim 12^{1/3}d\ln d$. By (8) we have $d\ln n=O(wH)=o(nH)$. The [upper bound (5) from the embedding rows](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) gives $E_P(n)\le(1/2+o(1))d\ln d$. At $v=\lceil4X/H\rceil$ the [two sides of (1)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-positive-excess-at-a-length-fixed-by-the-current-measure) give $E_P(v)\ge(1/2-o(1))d\ln d$. Thus (8) gives $w\asymp v$, and the same width comparison used after (8) gives $E_P(w)\sim d\ln d/2$. This proves the formula for $w$ in (14).

Every binary partition through $n$ lifts, since the absolute norm of a nonzero signed difference at $\alpha$ is at most $n^d e^{nH}<p$. By [the longer length formula (13)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#keeping-the-gain-at-all-longer-lengths) the negative log peak at every $v\le m\le n$ is

~~~math
                      mH+(1/2+o(1))d\ln d .
~~~

Indeed $E_P(v)\sim X/(2\cdot12^{1/3})<X/3$ eventually, the same asymptotic for the excess holds uniformly from $v-d$ through $n$ by monotonicity and the width comparison, and $n\sqrt H\exp(-c/H)=o(1)$ for fixed $c>0$. Between $w$ and $v$ the formula follows from (9). The projection upper bound contributes $O_b(d\ln(2n/d))=o(d\ln d)$ beyond $mH+E_P(m)$ for each fixed digit bound $b$. Thus the same estimate holds for log support. Substituting in the common-residue injection at $l$ and $2l$ proves (14).
