# Two fixed Fourier balls force a bounded polynomial at the original multiplier

Let $p$ be a prime, $x\in\mathbb F_p^\times$, and let $\|t\|_{\mathbb R/\mathbb Z}$ denote the distance to the nearest integer. For $b$ consecutive powers starting with one, define the frequency count
~~~math
 K(R)=\#\left\{\xi\in\mathbb F_p:
             \sum_{j=0}^{b-1}\|\xi x^j/p\|_{\mathbb R/\mathbb Z}^2\le R^2\right\}.
~~~
Use any integer widths $b=b(p)\to\infty$ with $3b\ln b\le\ln p$. In particular one can use $b=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. These are counts in a Euclidean ball of fixed total phase radius.

**Fix $0<R<1/2$ and $0<\eta\le1$. If $K(R/2)\ge\eta K(R)$, then at every sufficiently large input $x$ is a root modulo $p$ of a primitive irreducible integer polynomial $F$ from a fixed finite list depending only on $R,\eta$.** Specifically, put
~~~math
 r=2+\lceil\log_2(1/\eta)\rceil,\qquad h=R/(100r^2).
~~~
The list can be taken to consist of the polynomials with positive leading coefficient, nonzero constant term, degree $d<r$ and Mahler measure $M(F)\le 2\sqrt r/h$. This statement needs only the count ratio at the given multiplier and prime.

Conversely, for any fixed finite list of such polynomials there is a fixed $R_0>0$ such that at every sufficiently large reduction of each member of degree $d$,
~~~math
                        K(R_0/2)/K(R_0)=2^{-d}+o(1).
~~~
Consequently, existence of fixed $R,\eta$ for which the ratio is at least $\eta$ eventually along a sequence is equivalent to eventual coverage by a fixed finite list. For $n=\lceil\log_2 p\rceil$ and $\operatorname{ord}_p x\ge n$, the original $n$ powers at any input passing the ratio test have at least $p^{c(R,\eta)}$ distinct ordinary subset sums, with $c(R,\eta)>0$. Thus along every eligible sequence with subset-sum counts $p^{o(1)}$ the ratio tends to zero at each fixed $0<R<1/2$.

Earlier shell comparisons bound the degree on the full binary word at an input-dependent radius given by the minimum nonzero energy. Here the measurement on a shorter word at a fixed radius bounds both degree and measure. [Comparison at the minimum-energy scale](../2026-12-12/reading-the-degree-from-two-consecutive-energy-shells-at-one-prime.md) · [Degree and circle-root count from two thresholds at a marked unit](../2026-12-15/two-frequency-counts-recover-the-degree-and-the-number-of-circle-roots.md)

## From the two counts to short polynomial relations

Choose an integral representative $u$ of $(1,x,\ldots,x^{b-1})$ and set $\Lambda=\mathbb Z^b+\mathbb Z u/p$. Each residue of $\xi$ specifies one coset modulo $\mathbb Z^b$. As $2R<1$, there is at most one representative of this coset in the ball of radius $R$. Thus $K(R)$ counts exactly its lattice points.

Both counts also come from the same integral lattice theta series. With $L=p\Lambda\subseteq\mathbb Z^b$ and $\Theta_L(q)=\sum_{z\in L}q^{\|z\|_2^2}$,
~~~math
 K(t)=\sum_{m=0}^{\lfloor p^2t^2\rfloor}[q^m]\Theta_L(q)
                     \qquad(0<t<1/2).
~~~
For even $b$ this is a holomorphic modular form of weight $b/2$ on $\Gamma_0(4p^2)$ with its lattice character. Indeed the Gram form is twice the Euclidean form and $L\supseteq p\mathbb Z^b$, so each dual vector lies in $(2p)^{-1}\mathbb Z^b$ and its quadratic value has denominator dividing $4p^2$. This proves the asserted level divisibility. The ratio theorem consequently gives a finite arithmetic list from the relative mass of two initial coefficient windows of a single theta series. [Weil transformation on the zero component, Scheithauer, Proposition 4.5](https://www2.mathematik.tu-darmstadt.de/~scheithauer/papers/weil.pdf#page=14)

Write $\lambda_i$ for the successive Euclidean minima. We first show $\lambda_r(\Lambda)>h$ when $b\ge r$. Otherwise take $r$ independent vectors of length at most $h$, with integer span $\Gamma$. Their centered fundamental parallelepiped in their span has radius at most $\delta=rh/2$. Split $\Lambda$ into cosets of $\Gamma$. On a plane of such a coset at distance $t\le R/2$ from the origin, the two balls cut out balls of radii $a=\sqrt{R^2/4-t^2}$ and $B=\sqrt{R^2-t^2}$. Here $a/B\le1/2$ and $B\ge\sqrt3R/2$. Covering by translates of the parallelepiped gives an upper bound by the volume of radius $a+\delta$ divided by its covolume for the inner count. It gives a lower bound by the volume of radius $B-\delta$ divided by the same covolume for the outer count. The inner-to-outer ratio on every contributing coset is at most
~~~math
 \left(\frac{a+\delta}{B-\delta}\right)^r
 \le 2^{-r}\left(\frac{1+2\delta/B}{1-\delta/B}\right)^r
 < 2^{1-r}<\eta .
~~~
Indeed $\delta/B<1/(100r)$ and $\ln((1+2s)/(1-s))\le4s$ for $0\le s\le1/2$. Summing over the cosets meeting the inner ball contradicts the measured ratio.

The Euclidean transference inequality $\lambda_r(\Lambda)\lambda_{b-r+1}(\Lambda^*)\le b$ now supplies $b-r+1$ independent vectors in $\Lambda^*$ of norm at most $b/h$. A dual vector is exactly the coefficient list of an integer polynomial $Q$ of degree below $b$ with $Q(x)=0\bmod p$. [Banaszczyk, *New bounds in some transference theorems in the geometry of numbers*](https://doi.org/10.1007/BF01445125) · [Successive-minima formulation, Theorem 3.2.1](https://cs.nyu.edu/~exact/doc/thesis-huck.pdf#page=98)

Call the resulting polynomials $Q_1,\ldots,Q_{b-r+1}$. For large $b$ their nonzero contents have absolute value below $p$. Pick a primitive irreducible factor $F$ of $Q_1$ with $F(x)=0\bmod p$ and positive leading coefficient. It has nonzero constant term since $x\ne0$. By multiplicativity and the coefficient two-norm bound for Mahler measure, $M(F)\le M(Q_1)\le b/h$. If $F$ failed to divide a $Q_i$, their nonzero integer resultant would be divisible by $p$. Evaluation at the roots of $F$, including the leading coefficient factor, gives
~~~math
 |\operatorname{Res}(F,Q_i)|
 \le \|Q_i\|_1^{\deg F} M(F)^{\deg Q_i}
 \le (b^{3/2}/h)^b(b/h)^b <p .
~~~
The last strict inequality follows from $3b\ln b\le\ln p$ for sufficiently large $b$ at fixed $h$. Hence $F$ divides every $Q_i$ over $\mathbb Q$. The space of degree-below-$b$ multiples of $F$ has dimension $b-d$, so $d\le r-1$. The coefficient bound $\|F\|_1\le 2^dM(F)$ gives the preliminary estimate $\|F\|_1\le2^r b/h$.

## Short vectors in the recurrence space and its orthogonal complement

Let $\Sigma$ be the integral span in $\mathbb Z^b$ of the coefficient vectors of $F,TF,\ldots,T^{b-d-1}F$. Write $V$ for its real span and $W=V^\perp$, of dimension $d$. We first show that $\Lambda\cap W$ covers $W$ within Euclidean distance $o(1)$ uniformly in the preliminary bounds.

Put $k=b+d-1$ and $q=\lfloor(p-1)^{1/k}\rfloor$. Partition the unit cube into $q^k<p$ equal boxes and place in them the fractional-part vectors of $\xi(1,x,\ldots,x^{k-1})/p$ for all $\xi$. A difference of two vectors in one box gives a nonzero frequency and rational entries $t_0,\ldots,t_{k-1}$ of absolute value at most $1/q$, with $t_0\ne0$. Each consecutive $d+1$ entries satisfy the recurrence with coefficients $F$ modulo one. Their recurrence sums have absolute value at most $2^r b/(hq)<1$, because $q\ge b^{3-o(1)}$ under the width condition and $d<r$ is bounded. The sums therefore vanish exactly.

For $0\le j<d$ the vectors $(t_j,\ldots,t_{j+b-1})$ belong to $\Lambda\cap W$ and have length at most $\sqrt b/q$. To check independence, extend these rational entries to a bilateral recurrence sequence using the nonzero first and last coefficients of $F$. Its annihilator over $\mathbb Q[T]$ is generated by $F$ up to a scalar, since $F$ is irreducible and the sequence is nonzero. Any real dependence between the displayed rational vectors would give a rational dependence. The resulting linear combination of shifts of the extended sequence vanishes at $b\ge d$ consecutive positions. It also obeys the recurrence, hence vanishes everywhere. This would produce a nonzero annihilator of degree less than $d$. The $d$ vectors are thus independent. Their centered parallelepiped covers $W$ by translation with this sublattice, giving covering radius at most $d\sqrt b/(2q)=o(1)$ for $\Lambda\cap W$.

Next, the projection of $\mathbb Z^b$ onto $V$ equals the dual lattice $\Sigma^*$ taken inside $V$. In fact $\Sigma=V\cap\mathbb Z^b$. An integral polynomial in the real span is divisible by $F$ over $\mathbb Q$ by polynomial division, and the quotient is integral by primitivity and Gauss's lemma. Thus $\Sigma$ is primitive, and every integral functional on it extends to $\mathbb Z^b$ by completing a basis. Orthogonal projection represents exactly these restrictions.

Orthogonalize the displayed basis of shifts of $F$ in increasing order. Each Gram–Schmidt length is at least $M(F)$: after subtracting a real linear combination of the preceding shifts the new vector represents $F$ times a monic real polynomial. For every such monic factor $Q$, Parseval and Jensen give $\|FQ\|_2\ge M(FQ)\ge M(F)$. The dual basis in reverse order has reciprocal Gram–Schmidt lengths, all at most $1/M(F)$. Indeed the reversed dual vector at primal index $i$ is orthogonal to the preceding primal vectors, and its inner product with the $i$th primal orthogonalized vector equals one. Removing the later dual directions thus leaves that primal orthogonalized vector divided by its squared norm.

Take the first $r$ dual vectors in reverse order, which exist for $b-d\ge r$. For each, subtract integer multiples of its predecessors in decreasing order to make every coefficient along previous Gram–Schmidt vectors have absolute value at most $1/2$. This leaves $r$ independent members of $\Sigma^*$ with lengths at most $\sqrt{1+(r-1)/4}/M(F)\le\sqrt r/M(F)$. Lift each to a vector of $\mathbb Z^b$ via the projection just proved. Subtract a point of $\Lambda\cap W$ within $d\sqrt b/(2q)$ of its $W$-component. The resulting $r$ vectors belong to $\Lambda$ and remain independent because their projections are independent. Hence
~~~math
       h<\lambda_r(\Lambda)\le \frac{\sqrt r}{M(F)}
                                     +\frac{d\sqrt b}{2q}.
~~~
For large $b$ this gives $M(F)\le2\sqrt r/h$. The coefficient bound and $d<r$ now give a fixed finite list of integer polynomials.

## Converse and growth of ordinary subset sums

For a fixed finite list choose $0<R_0<1/2$ with $R_0\max_F\|F\|_2<1$. If $F(x)=0\bmod p$, every pairing of a point in $\Lambda$ with a shift of $F$ is integral. On the radius-$R_0$ ball the pairing has absolute value below one, so every such point lies in $W$. The preceding pigeonhole construction, now with fixed $F$, gives covering radius $\delta'=o(1)$ for $\Lambda\cap W$. For either fixed $t=R_0$ or $R_0/2$, tiling by its Voronoi cells bounds $K(t)$ between the volumes of the $d$-balls of radii $t-\delta'$ and $t+\delta'$, each divided by its covolume. Taking the ratio gives $2^{-d}+o(1)$, uniformly over the finite list and the reducing roots.

For the growth statement discard the cyclotomic members of the finite list. If $F=\Phi_j$ and $F(x)=0\bmod p$, the order of $x$ divides $j$, so the cutoff $\operatorname{ord}_p x\ge n\to\infty$ excludes them. For each remaining $F$ choose a root $\alpha$. If $F$ is monic with constant term of absolute value one, Kronecker's theorem supplies a conjugate $z$ with $|z|>1$. Choose a fixed stride $s_F$ with $|z|^{s_F}\ge2$. Distinct binary words supported on the multiples of $s_F$ have different values at $\alpha$ because their highest differing term at $z$ dominates the sum of all earlier differing terms. For the other primitive irreducibles use $s_F=1$. A nonzero signed difference with initial zeros trimmed is monic up to sign with constant term $\pm1$. Every primitive irreducible divisor then has unit leading and constant coefficients by Gauss's lemma. Thus in this case even the full list of binary words has distinct native values.

Set $\delta_F=\min(1/2,\ln2/[4(1+\ln M(F))])$ and $m=\lfloor\delta_F n\rfloor$. Whenever a difference polynomial $D$ of two $m$-site binary words is nonzero at $\alpha$,
~~~math
  1\le|\operatorname{Res}(F,D)|\le m^d M(F)^{m-1}<p
~~~
for all sufficiently large $p$. Here $d$ is fixed and $n=\lceil\log_2p\rceil$. The difference cannot vanish at $x$, since otherwise $p$ would divide the resultant. At least $2^{\lfloor m/s_F\rfloor}$ distinct ordinary subset sums therefore survive on these sites. Taking the minimum positive exponent over the finite list proves the stated $p^{c(R,\eta)}$ bound. Whether every eligible multiplier has exponential growth remains open.

## When the ratio between the two counts grows

Fix $0<R<1/2$, take $n=\lceil\log_2p\rceil$, $b=\lfloor\log_2 n\rfloor$, and assume $\operatorname{ord}_p x\ge n$. Measure
~~~math
 s=\log_2\frac{K(R)}{K(R/2)},\qquad g=\frac1n\ln Y_n(x),
 \qquad L(t)=\left(\frac{\ln t}{\ln\ln t}\right)^3
~~~
where $Y_n(x)$ counts the distinct ordinary binary sums and $L$ is used at sufficiently large arguments. Write
~~~math
 \mathcal D=\liminf_{\deg\alpha\to\infty} L(\deg\alpha)\ln M(\alpha)
~~~
over nontorsion algebraic units. Louboutin's degree-height bound gives $\mathcal D\ge9/4$, with infinity allowed. **Along every sequence with $s\to\infty$ and $\lfloor s\rfloor+2\le b$,**
~~~math
                              \liminf L(s)g\ \ge\ \mathcal D .
~~~
In particular this covers $s\le b-2$. The lower bound also holds with $g$ replaced by $-n^{-1}\ln\max_y\Pr(S_n=y)$ for the sum $S_n$ of independent fair binary digits at the same powers. The statistic uses only the two frequency counts at the original multiplier. [Louboutin's asymptotic constant, as stated by Voutier](https://arxiv.org/pdf/1211.3110#page=2) · [Growth from a short signed collision](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md)

To verify uniformity when $s$ grows, take $r=\lfloor s\rfloor+2\le b$ and $h=R/(100r^2)$. The slice estimate is strictly below $2^{1-r}<2^{-s}$, hence $\lambda_r(\Lambda)>h$ as before. The log upper bound for every resultant used to get the common factor is now $O_R(b\ln b)=o(\ln p)$, even at $r=b$. This gives a marked $F$ with $d\le r-1$, $M(F)\le b/h$ and $\|F\|_1\le2^d b/h$. For the pigeonhole denominator $q$ one has $\ln q\gg 2^b/b$ because $b+d-1\le2b$ and $n\ge 2^b$. Consequently $\|F\|_1/q=o(1)$ and $d\sqrt b/q=o(h)$ uniformly. The $d$ independent vectors in $\Lambda\cap W$ still have lengths at most $\sqrt b/q$.

Use just $r-d$ independent reduced dual vectors in $V$, available since $b-d\ge r-d$. Their lifts, together with the $d$ vectors in $W$, are independent, by projecting any dependence onto $V$. The same tangential approximation gives
~~~math
 h<\lambda_r(\Lambda)\le
 \max\!\left(\frac{\sqrt b}q,\,
        \frac{\sqrt{r-d}}{M(F)}+\frac{d\sqrt b}{2q}\right).
~~~
In particular $M(F)\ll_R r^{5/2}$. A cyclotomic $F=\Phi_j$ would require $\operatorname{ord}_p x\mid j$ but $j\le2\varphi(j)^2=2d^2\le2b^2<n$ for large $p$. The elementary totient inequality follows by multiplying $\varphi(\ell^a)^2/\ell^a$ over prime powers, each factor at least one except at $\ell^a=2$. We have therefore obtained a nontorsion marked root with $0<H=\ln M(F)\ll_R\ln(2r)$.

Write $Q=\ln p$ and take
~~~math
 m=\min\bigl(n,\lfloor(Q-d\ln n-1)/H\rfloor\bigr).
~~~
Here $d\ln n=O(b^2)=o(Q)$, so $m\ge1$ eventually and $m/n\gg_R1/\ln(2r)$. The earlier resultant comparison shows that the full equality pattern at width $m$ coincides with the pattern at a complex root of $F$. This includes the nonmonic case. If $F$ is not a monic unit polynomial, all the binary words have distinct native values as above. For a monic unit polynomial put $v=\sqrt{1-e^{-2H}}$. Every native endpoint of $m$ fair bits has probability at most $e^{-m I(H)}$, where
~~~math
 I(H)=\tfrac12\big((1+v)\ln(1+v)+(1-v)\ln(1-v)\big).
~~~
This is an increasing positive function with $I(H)/H\to1$ as $H\downarrow0$. Appending independent positions cannot increase the largest endpoint probability, and the reciprocal of that probability is a lower bound for the support size. Thus for either claimed rate at width $n$ we have the lower bound $(m/n)I(H)$ in the monic unit case and $(m/n)\ln2$ in the other case. [Native bound on every binary fiber](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Call either normalized rate $g'$. On any subsequence with $L(s)g'$ bounded one has $g'\ln(2r)\to0$ since $r=s+O(1)$. The prefix estimates exclude the nonmonic and nonunit cases, and force $H\to0$ in the monic unit case. The protected width is now the full $n$, so $g'\ge I(H)=(1-o(1))H$. Also $d\to\infty$ by finiteness of bounded-degree integer polynomials of bounded measure. As $d\le r-1\le s+1$, eventual monotonicity of $L$ gives $L(d)\le(1+o(1))L(s)$. The definition of $\mathcal D$ proves the stated lower limit, including divergence if $\mathcal D=+\infty$.
