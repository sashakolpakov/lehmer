# A cut estimate from the covariance of two parts

In the [ordinary sampling experiment](localization-of-the-posterior-for-ordinary-powers.md#experiment-and-conclusion), the entropy across a cut can be bounded using the **loss in Gram determinant after joining the two intervals**. Sparsity subtracts a further term. We apply this to the time for which signed pairs increase the entropy. One determinant at a width depending on degree and sampling rate suffices, even for arbitrarily long words. A substitution in the minimal polynomial allows the degree and sample count to be measured separately on each residue class.

## The determinant and the sampling rate

Let $\beta$ be a nontorsion algebraic unit with minimal polynomial $P$ of degree $d$ and $H=\ln M(P)\le1/1000$. Write $`V_j`$ for the matrix of $1,\beta,\ldots,\beta^{j-1}$ in the power basis. For $j\ge d$ and $k\ge0$ set

~~~math
 F_j=\tfrac12\ln\det(V_jV_j^{\mathsf T}),\qquad
 E(k)=F_{k+d}-kH .
~~~

Thus $E(k)$ uses $k$ shifts of $P$. Indeed the coefficient vectors of those shifts are an integral basis of the kernel of $`V_{k+d}`$ on the integer lattice, by monic division. The matrix maps onto the standard lattice by its first $d$ columns. Completing the kernel basis by those coordinate vectors and projecting the latter orthogonally off the kernel gives the reciprocal covolume, so the log covolume of the kernel is $`F_{k+d}`$. Any $d$ consecutive powers give an integral basis since multiplication by $\beta$ is unimodular. In particular the Gram determinant is the same on every translate of a whole interval.

At each site independently take a Bernoulli or Poisson number of occurrences of mean $q$, with one convention throughout. Reveal the list, then use one independent fair bit per occurrence. Denote by $`G_j(q)`$ the entropy in **bits** of the sum on $j$ consecutive sites given the list. We also allow reduction at an $n$-bit prime with

~~~math
                 d\ln(20n)+nH<(n-1)\ln2,                         \tag{1}
~~~

using only subintervals of $[0,n)$. For a cut into lengths $l,r$ put $N=l+r$ and $`g(q)=G_l(q)+G_r(q)-G_N(q)`$. This is the entropy of the left sum given the total and list.

For $l,r\ge2d$ and $0\le q\le1$, put $k=\min(l,r)-d+1$. We have

~~~math
 \boxed{\displaystyle
  g(q)\ln2\le F_{l+d}+F_r-F_N
       +\tfrac d2\ln\big(q+4(F_k-F_{k-1})\big)+O(d).}             \tag{2}
~~~

The $d$ sites at the beginning of the right interval occur in **both** matrices in the numerator. Below we give the determinant correction for this overlap.

Fix $0\lt q\le1/4$ and set

~~~math
 m=\lceil d^2/q\rceil,\qquad
 D=d+\min\!\left\{d\ln(2d),\,
               \left(E(m)+\tfrac d2\ln(q+H)\right)_+\right\}.
                                                                    \tag{3}
~~~

At midpoint cuts, uniformly for $Nq\ge d^2$ and $0\le u\le 3q$,

~~~math
                 g(u)\ll D+d\ln(Nq/d^2).                          \tag{4}
~~~

For the critical range $q\ge H/2$, the loss subtracted in (3) is $\tfrac d2\ln(1/q)+O(d)$. Write $`u_i=|\ln|\beta_i||`$ for the distances from the circle of the conjugates in log radius, with $q/0=+\infty$. For $q\ge H/2$ we obtain

~~~math
 D\ll d+\left(d\ln d-\ln|\mathop{\mathrm{disc}}P|\right)_+
              +\sum_{i=1}^d\ln^+\!\min\!\left(d,\frac q{d u_i}\right).
                                                                    \tag{5}
~~~

In particular, a $d\ln d$ loss can be avoided if the discriminant deficit and the sum of these truncated radial terms are both $o(d\ln d)$. The formula retains a cost of $\ln d$ per neutral conjugate in (5).

## Estimating the partial sum from the total

First work at the unit. Use the first $d$ powers of the right part as basis and let $A,B$ be the sums of the outer products of the columns on the left and right, respectively. In these coordinates $B\succeq I$. Put

~~~math
 A'=A+I,\qquad
 J=((A')^{-1}+B^{-1})^{-1},\qquad
 W=A'(A'+B)^{-1}.
~~~

At a fixed list subtract the conditional means and denote the two centered readings by $X,Y$. Add to $X$ an independent uniform point $U$ of the centered unit cube. The possible $X$ belong to a translate of the integer lattice so the conditional differential entropy of $X+U$ given $X+Y$ and the list is $g(q)\ln2$, averaging over the lists. Subtract $W(X+Y)$ before removing the conditioning. The resulting covariance, now averaged over the lists, is

~~~math
 \frac1{12}I+\frac q4\big((I-W)A(I-W)^{\mathsf T}+WBW^{\mathsf T}\big)
                 \preceq\frac1{12}I+\frac q4 J .
~~~

Indeed the two conditional covariances average to $qA/4,qB/4$, and replacing $A$ by $A'$ gives the matrix $J$ in parentheses, by multiplication. Gaussian maximality and the arithmetic-geometric mean inequality give

~~~math
 \begin{aligned}
 g(q)\ln2
    &\le\tfrac12\ln\det(I+qJ)+O(d)
    \\ &\le\tfrac12\ln\det J
            +\tfrac d2\ln\big(q+d^{-1}\mathop{\mathrm{tr}}J^{-1}\big)+O(d).
 \end{aligned}                                                       \tag{6}
~~~

Here the exact determinant is

~~~math
 \tfrac12\ln\det J
   = F_{l+d}+F_r-F_N-\tfrac12\ln\det\big(I+(A+B)^{-1}\big).
~~~

Indeed $\det J=\det A'\det B/\det(A'+B)$, and $A'+B=A+B+I$ counts the shared sites twice. The last correction lies between $-d\ln(2)/2$ and zero since $A+B\succeq I$.

For a column $v$ of a consecutive block with Gram matrix $C$ call $v^{\mathsf T}C^{-1}v$ its leverage. In a block of length $k\ge d+1$ either endpoint has leverage $`1-\exp(-2(F_k-F_{k-1}))`$ by deleting it and applying the determinant lemma. Enlarging the block decreases leverage weakly. Each shared column can be made the right endpoint of a $k$-block inside the augmented left interval and the left endpoint of a $k$-block inside the right interval. Summing over the shared basis gives

~~~math
  \mathop{\mathrm{tr}}((A')^{-1}+B^{-1})
                   \le4d(F_k-F_{k-1}).
~~~

This proves (2). For reduction, any list with at most $2n$ occurrences has exactly the same partition of binary words by their sum, also on either subinterval. A difference nonzero at the unit has absolute norm at most $(2n)^d e^{nH}\lt p$ by (1). The expected number of occurrences on the complementary event is $O(1)$ by the Poisson tail at mean at most $n$. This pays the entire entropy cost there.

## A single width for all large cuts

The increments of $E$ are nonnegative and nonincreasing. Orthogonalizing consecutive shifts expresses the increment before subtracting $H$ as the log of the least coefficient two-norm of $P$ times a real monic polynomial of the prescribed degree. Jensen gives the lower bound $H$, and shifting any trial by one gives monotonicity. Hadamard applied after changing to the embedding matrix gives

~~~math
 E(v)\le(d-1)H-\tfrac12\ln|\mathop{\mathrm{disc}}P|
           +\tfrac12\sum_i\ln\!\big(C\min(v+d,1/u_i)\big).           \tag{7}
~~~

In fact the absolute determinant of the basis change is the square root of the absolute discriminant. After removing the largest modulus in each geometric row, its squared norm is bounded by the indicated geometric sum.

We use the bounded increment on doubling

~~~math
                  E(2v)-E(v)\ll d\qquad(v\ge d^2/16).              \tag{8}
~~~

For $v\ge4d$ the [angular comparison (4), (6), (7)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
  E(2v)-E(v)\le d/2+C(E(v)+d)/\ln(v/d).
~~~

Indeed the variational majorant costs at most $d/2$ at $v$ and increases by at most $`v\bar h_v`$, bounded there by $`C\mathcal E(\nu_v)/\ln(v/d)`$. The argument for contracted roots passes to the limit in both determinants. Since the absolute discriminant is at least one, (7) gives (8) in this range. If $d^2/16\le v\lt4d$ then $d$ is bounded and (7) suffices.

At a midpoint with $Nq\ge d^2$, we have $N\ge4d^2$. Thus $k-d\asymp N$ and concavity with (8) gives $`F_k-F_{k-1}\le H+O(d/N)`$ by averaging the last half of the increments up to $k-d$. Also

~~~math
      F_{l+d}+F_r-F_N=E(l)+E(r-d)-E(N-d)\le E(l).
~~~

Hence (2) at $u\le3q$ gives $g(u)\ln2\le E(N)+\tfrac d2\ln(q+H)+O(d)$. Repeated doubling from $m$ in (8) bounds $E(N)$ by $E(m)+O(d(1+\ln(Nq/d^2)))$. The [elementary cut estimate (4)](localization-of-the-posterior-for-ordinary-powers.md#the-cost-in-entropy-of-a-cut) gives $g(u)\ll d\ln(2d+2Nu)$ as well. Taking the better bound proves (4). For $q\ge H/2$, substitution of $m$ into (7) gives

~~~math
 E(m)+\tfrac d2\ln(q+H)
     \le\tfrac12\left(\sum_i\ln\min(d^2,q/u_i)
                               -\ln|\mathop{\mathrm{disc}}P|\right)+O(d).
~~~

Subtract $\ln d$ in each summand and take positive parts to get (5).

## Consequence for replacing ordinary samples

Use [the signed pair experiment](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#one-experiment-in-the-prime-cycle) on the prime reduction in (1). In detail, start with a Poisson number of independent ordinary draws of mean $M$ with uniform sites. Replace a fraction $t$ by using independent Poisson means $(1-t)M$ for ordinary weights and $tM$ for signed pairs $x^i\pm x^j$, with independent uniform indices and fair signs. Each weight carries just one fair bit. Write $G(t,M)$ for the mean entropy in bits given the lists. For the law $\mu$ of the sum $Z$ at fixed lists put

~~~math
         A_t=\frac1n\sum_{i=0}^{n-1}
                      \min(1,\mu(Z+x^i)/\mu(Z)).
~~~

Use the crossing $`\mathbb E A_0=1/2`$, with $q=M/n\le1/4$. There exist absolute $c,\gamma\gt0$ and $C$ sufficiently large such that

~~~math
  M\ge CD^2\quad\Longrightarrow\quad
  \frac{G(t,M)-G(0,M)}{tM}\ge 2\gamma\qquad(0\lt t\le c/D).          \tag{9}
~~~

We give the argument so the scale at which (4) is needed is explicit. For the ordinary Poisson list on $N$ sites let $`J_N(v)=G_N'(v)/N`$ be the information about one extra fair bit in a uniform direction, averaged over lists and directions. It decreases in $v$ by data processing. For a midpoint cut with $Nq\ge d^2$ and $q/2\le v\le2q$, the [smoothing argument (5)](localization-of-the-posterior-for-ordinary-powers.md#smoothing-the-loss-at-one-position) gives

~~~math
      0\le g'(v)/N\ll
               \frac{D+d\ln(Nq/d^2)}{\sqrt{Nq}}.                    \tag{10}
~~~

Indeed the derivative is a nonnegative sum of Poisson terms $e^{-Nv}v^j$ with constant coefficients. The integral of each term over $v\pm\sqrt{v/N}/8$ dominates an absolute constant times its value at $v$ times the window length. This follows by taking the half-window toward its mode and comparing the ratio to that for $j=Nv$. The upper endpoint is at most $3q$ so (4) applies.

Let $K\ge 4d^2$ and $Nq\ge K$. Split at midpoints to depth $`\lfloor\log_2(Nq/K)\rfloor`$. The final intervals have lengths times $q$ between $K/2$ and $3K$. If $\overline J(v)$ denotes the length-weighted mean on these intervals, then

~~~math
     0\le \overline J(v)-J_N(v)\ll
              L_K:=\frac{D+d\ln(K/d^2)}{\sqrt K}.
~~~

This follows by telescoping (10). A level $j$ above the last contributes $O((D+d\ln(K/d^2)+dj)/\sqrt{2^j K})$. The mean square change in the average overlap $`A_0`$ when one uses the corresponding local noise for each test is $`O(L_K)`$ at rate $q$. Indeed the information loss in passing directly from local to full noise is the mean posterior relative entropy. Pinsker bounds the posterior squared change, restricting to the fresh bit being zero costs a factor two, and the overlap test is $4$-Lipschitz in that posterior, as in the [posterior comparison (6)](localization-of-the-posterior-for-ordinary-powers.md#local-posteriors-and-variance). Average over positions by Jensen. The local averages on distinct intervals are independent, so at $N=n$ we have

~~~math
                     \mathop{\mathrm{Var}} A_0\ll L_K+K/M .            \tag{11}
~~~

On each final interval the change from $v$ to $(1+\eta)v$ costs $O(\eta\sqrt K)$ in information for $0\lt\eta\le1$, $q/2\le v\le q$. This is Pinsker on the Poisson count laws with relative entropy $O(K\eta^2)$, since conditioned on the count the sampling is unchanged. Thus

~~~math
          J_N(v)-J_N((1+\eta)v)\ll L_K+\eta\sqrt K.                 \tag{12}
~~~

For each $0\le s\le c/D$ take the ordinary list of rate $v=(1-s)q$ on $n$ sites. Independently add either $sM$ ordinary or $sM$ signed-pair samples in Poisson mean. In either case, the loss in ordinary test information is at most

~~~math
             J_n(v)-J_n((1+\eta)v)+sM/(\eta n v).
~~~

In fact the entropy increase on adding the independent list lies in $[0,sM]$ at every ordinary rate. Its negative derivative in that rate is $n$ times the information loss, holding the added list fixed in law. Integrate and use monotonicity of the augmented information as in [the extra-list estimate (7b)](localization-of-the-posterior-for-ordinary-powers.md#a-larger-range-for-the-added-edges-on-powers). Each addition therefore changes the mean overlap score in mean square by $`O(L_K+\eta\sqrt K+s/\eta)`$ by the same posterior comparison.

Choose $K=B^2D^2$ and $\eta=1/(B^2D)$ with $B$ a sufficiently large absolute constant. Then $`L_K\ll(1+\ln B)/B`$, since $D\ge d$. Choose $C$ sufficiently large after $B$ and $c$ sufficiently small. By (11), the two comparisons to the common ordinary list and the crossing condition give $`\mathbb E(A_s-1/2)^2\le1/8`$. Finally the [gain inequality (6)](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#what-the-derivative-measures-on-one-word) bounds the left side of (9) below by

~~~math
            \frac{c_1}{t}\int_0^t
                 \big(\mathbb E[A_s(1-A_s)]\big)^2\,ds-O(M^{-1/2})
~~~

for an absolute $`c_1\gt0`$. The expectation inside is at least $1/8$, proving (9).

## Separating independent residue classes

More generally suppose $`P(T)=P_0(T^a)`$, $a\ge1$. Compute $D'$ by (3) for $`P_0`$ of degree $d'=d/a$ at the **same** rate $q$. Under the same hypothesis (1) and crossing condition,

~~~math
 \boxed{\displaystyle
 M\ge C a(D')^2\quad\Longrightarrow\quad
 \frac{G(t,M)-G(0,M)}{tM}\ge2\gamma\qquad(0\lt t\le c/D').}          \tag{13}
~~~

Moreover if $a$ and $M$ are both sufficiently large absolute numbers, without a lower bound on $M/a$ the gain is at least $2\gamma$ for

~~~math
                     0\lt t\le\frac{c}{1+\sqrt{M/a}} .              \tag{14}
~~~

The constants in these statements may be chosen in common by decreasing $c,\gamma$ and increasing $C$.

Indeed $`P_0`$ is irreducible, $\beta^a$ has log measure $H$, and $1,\beta,\ldots,\beta^{a-1}$ are independent over $\mathbb Q(\beta^a)$ by the degree ratio. In the native ordinary experiment there is an independent sum for each residue class modulo $a$. Given the list, the total determines every one of these sums. Ordinary information is therefore exactly the length-weighted average of the class informations, and the overlap test for each position uses only the noise in its own class. The same formulas for the prime experiment have error $`O(e^{-c_2 n})`$ for some absolute $`c_2\gt0`$ at all rates up to $2q$. Indeed at most $2n$ ordinary occurrences plus the fresh test suffice outside this exceptional probability, and the norm bound in (1) then preserves all translated equalities for the tests as well. In particular it transfers the variance bound, since the scores are bounded.

For (13) apply (11) and (12) on each native class, of length $N$ equal to either rounding of $n/a$, with $K=B^2(D')^2$ and $D',d'$ in place of $D,d$. We have $Nq\ge M/a-q\ge K$ after increasing $C$. The proof of (11) on a class bounds the variance about its own mean and requires no local crossing. Averaging the variance bounds and using (12) for the weighted mean gives the two estimates for the original ordinary experiment, up to the exponential error and with $K/M$ replaced by $O(aK/M)$. The two independent additions are compared at the prime directly using that full ordinary information, so no independence across classes is required of the signed pairs. This proves (13).

For (14), the native variance of the full ordinary average is at most $\max N/n\le2/a$ by independence, since $a\le d\le n$. In place of (12), compare Poisson counts in each class directly. This gives a loss $O(\eta\sqrt{1+M/a})$ in the full mean information, apart from the exponential error. Use $`\eta=c_3/(1+\sqrt{M/a})`$ with $`c_3`$ small and then $c$ sufficiently small compared to $`c_3`$ in the two additions. As before the squared deviation from $1/2$ stays below $1/8$ and the gain inequality applies.

Combining (13) and (14), for every sufficiently large $a$ the interval of positive gain extends to

~~~math
                 \frac{c'}{\min(D',1+\sqrt{M/a})}
~~~

with no further sample count condition. In fact, at the native unit a test in an empty class has zero overlap. The mean overlap is thus at most $2M/a$ by the expected count in the tested class. In view of the prime transfer and $n\ge a$, the crossing forces $M\ge a/5$ for large $a$, enough for (14). If $M\lt Ca(D')^2$, the denominator in (14) is at most $(1+\sqrt C)D'$. Otherwise use (13).

These estimates allow a smaller denominator for units with favorable determinants or a large substitution. They do not bound (3) uniformly for units with no substitution. In particular a large collection of neutral roots can still give a logarithmic factor in the degree, and an absolute lower bound on the first drop remains open.
