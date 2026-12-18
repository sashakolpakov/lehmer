# One factor at all depths and an Abel test in every prime cycle

There is a test at each individual prime, with no averaging over primes. It uses ordinary subset sums in the additive group of that prime. The allowed weights are solutions of linear recurrences with a prescribed characteristic polynomial. Powers of that polynomial supply successive readings.

The key fact is simultaneous. If the binary words satisfy congruences at many roots modulo $p$, one integer polynomial $P$ works at **every depth**. Every pair agreeing at depth $t$ has difference divisible by $P^t$ over the integers. We bound the union of the exceptional roots over all depths by charging successive lattice indices to the same determinant.

## A finite cyclic problem

Let $p$ be a sufficiently large prime and $n=\lceil\log_2 p\rceil$. Use the monic squarefree polynomials $F\in\mathbb F_p[T]$ of degree $f$ with
~~~math
           5\ln n\le f\le10\ln n
~~~
whose roots in the algebraic closure are nonzero of multiplicative order above $2n\ln n$. The family is nonempty for all sufficiently large primes, as shown below.

For each $t\ge1$, write $F^t=\sum_{i=0}^{ft}c_iT^i$. Let $B_t(F)$ be the **largest** number of distinct subset sums of $w_0,\ldots,w_{n-1}$ in $C_p$ among the sequences satisfying
~~~math
                 \sum_{i=0}^{ft}c_i w_{i+j}=0
                           \qquad(0\le j\lt n-ft).
~~~
If $ft\ge n$ there are no constraints and $B_t(F)=p$, using $w_i=2^i$. Set $B_0=1$. Each admissible sequence remains admissible at the next depth by multiplication by $F$, so the counts are nondecreasing.

**Question.** Is there an absolute integer $C$ such that, for infinitely many primes, **every** allowed $F$ satisfies
~~~math
           \boxed{\displaystyle
              \prod_{t=1}^{k-1} B_t(F)\ \ge\ p^{\,k-1-C},
                          \qquad k=\lceil n/f\rceil ?}                  \tag{1}
~~~
One can restrict $p$ to any prescribed infinite sequence of primes. The same question results if the family is restricted to $F=Q(T^j)$ with $Q$ monic irreducible over $\mathbb F_p$ and $j$ a power of two, including one.

**Theorem.** A positive answer is equivalent to uniform exponential growth of the ordinary subset sums of $1,x,\ldots,x^{n-1}$ for every sufficiently large prime and every multiplier of order at least $n$. In fact put
~~~math
       b_t=\frac{\ln B_t(F)}{\ln p},\qquad
       g_{p,F}(z)=\sum_{t=0}^{k-1}(b_{t+1}-b_t)z^t,\qquad
       D_p=\max_F g_{p,F}'(1).
~~~
These polynomials have nonnegative coefficients summing to one. Write $H_d$ for the minimum log measure of a nontorsion algebraic unit of degree at most $d$, and $`H_*`$ for their infimum. At every sufficiently large prime, with $m=\lfloor5\ln n\rfloor$,
~~~math
       \frac{\ln2}{2H_m}-\frac12-o(1)\ \le D_p\ll \frac1{H_n}.          \tag{2}
~~~
The maximum $D_p$ has a limit, possibly infinite. It is finite precisely when $`H_*>0`$. Thus boundedness on any unbounded sequence is enough. We also have an exact Abel limit
~~~math
    \boxed{\displaystyle
       \lim_{r\uparrow1}\lim_{p\to\infty}\min_F g_{p,F}(r)
       =\begin{cases}
          1 & H_*>0,
          \\ 0 & H_*=0 .
        \end{cases}}                                                  \tag{3}
~~~
The [first-order limit (15)](#the-first-order-limit-along-every-approach-to-the-endpoint) holds along every simultaneous approach to the endpoint. All conclusions hold for either family above. Compare the [earlier Abel test on a selection of primes](when-the-abel-limit-commutes-with-growing-prime-size.md) and the [single-depth recurrence construction](the-native-binary-growth-rate-in-scalar-recurrence-words-at-every-prime.md). We use the [equivalence for ordinary geometric progressions](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) only to translate $`H_*>0`$ into the ordinary growth statement.

## Passing from scalar sums to vector counts

Let $Y_t$ be the number of binary word remainders modulo $F^t$ over $\mathbb F_p$ at width $n$, including $Y_0=1$. Put $s_t=(\ln Y_t)/(n\ln2)$. We have
~~~math
                Y_t/3\le B_t\le Y_t,\qquad
                |s_t-b_t|\ll 1/n.                                     \tag{4}
~~~
Indeed the weight sequences are exactly the values on $1,T,\ldots,T^{n-1}$ of linear functionals on $\mathbb F_p[T]/(F^t)$. Values on initial monomials may be prescribed freely through degree $ft-1$ and the recurrence then determines the rest. A uniformly random functional identifies each pair of distinct vector endpoints with probability $1/p$. Thus some functional has at most $Y_t+Y_t(Y_t-1)/p\le3Y_t$ ordered equal-image pairs, counting the diagonal. Cauchy–Schwarz gives (4), using $2^n<2p$ and $n\ln2-\ln p<\ln2$.

For a profile $s_0=0$, $s_t=1$ for $t\ge k$, write $g_s(z)=\sum_{t=0}^{k-1}(s_{t+1}-s_t)z^t$. Then
~~~math
           g_s(r)=(1-r)\sum_{t\ge1}s_t r^{t-1}\quad(0\le r<1),
                  \qquad g_s'(1)=\sum_{t\ge1}(1-s_t).                  \tag{5}
~~~
By (4) replacing $g_{p,F}$ by $g_s$ costs $O(1/n)$ on $[0,1]$ and $O(1/\ln n)$ in the endpoint derivative, since $k-1<n/f$. This small **total** error allows the passage back to scalar subset counts even at the endpoint. Equation (5) applied to $b_t$ gives exactly (1) when $g_{p,F}'(1)\le C$.

## One integer factor through every depth

Call a polynomial signed if its coefficients belong to $`\{-1,0,1\}`$. Say that a nonzero signed polynomial of degree below $n$ is a return at depth $t$ if its reduction is divisible by $F^t$. These are exactly the nonzero word differences giving equal vector readings at that depth.

**Lemma.** If any return exists at positive depth, there is a monic irreducible polynomial $P\in\mathbb Z[T]$ of a nontorsion algebraic unit, of degree below $n$, such that
~~~math
                P^t\mid Z\quad\text{for every return }Z
                              \text{ at every depth }t\ge1.            \tag{6}
~~~
In fact at all but at most $3n\ln n/\ln p$ roots of $F$ one can choose such a $P$ reducing simply to zero at that root.

Let $T_0<k$ be the last depth with a return. For $1\le t\le T_0$ let $D_t$ be the monic gcd over the rationals of all returns at that depth. Each return has leading coefficient $\pm1$, so $D_t$ is integral. We have $D_t\mid D_{t+1}$ where both exist, and $D_t(0)\ne0$ since we can remove initial zeros from any return. Write $W=2n$ and define
~~~math
       L_t=D_t\mathbb Z[T]_{\lt W-\deg D_t},\qquad L_{T_0+1}=0.
~~~
These lattices are saturated in the ambient coefficient lattice by monic division.

At each depth the shifts of returns that fit at width $W$ span $L_t$ over the rationals. To check this fix one return $Q$ of that depth. After dividing all rows by $D_t$, the shifts of $Q/D_t$ supply all its multiples that fit. Modulo $Q/D_t$ the other divided returns generate the unit ideal by the gcd property, so their shifts through exponents below $\deg(Q/D_t)$ span the quotient. They fit since the original degrees are below $n$ and $W=2n$. This includes a constant $Q/D_t$, with zero quotient space.

Work down from $T_0$ to $1$. At step $t$, extend a basis of **all of $L_{t+1}$** by independent shifts of returns at depth $t$ to full rank in $L_t$. Denote the resulting lattice by $M_t$ and its index in $L_t$ by $I_t$. Each added row has Euclidean norm at most $\sqrt n$. Therefore
~~~math
       I_t\det L_t\le\det L_{t+1}\,
                  n^{(\mathop{\mathrm{rank}}L_t-\mathop{\mathrm{rank}}L_{t+1})/2},
              \qquad \sum_{t=1}^{T_0}\ln I_t\le n\ln n .              \tag{7}
~~~
Here determinants are covolumes. The second inequality telescopes since $\det L_1\ge1$ and the ranks increase by at most $2n$ in total.

For a root $y$ of $F$ let $m_t(y)$ be its multiplicity in $\overline D_t$, with $m_{T_0+1}(y)=+\infty$. The reduction of every row of $M_t$ vanishes to order at least $\min(t,m_{t+1}(y))$ at $y$. The ambient shifts of $D_t$ already account for $m_t(y)$. Thus
~~~math
        v_p(I_t)\ge\sum_{F(y)=0}
                        \big(\min(t,m_{t+1}(y))-m_t(y)\big)_+.          \tag{8}
~~~
Indeed write the rows in the integral shift basis of $D_t$. Their reduced cofactors are multiples of the polynomial on the indicated roots with the displayed excess multiplicities. It is defined over $\mathbb F_p$ by Frobenius invariance and divides $F^t$, of degree below $n$. Its degree is therefore at most the rank $W-\deg D_t$, so divisibility imposes exactly that many linear conditions. The resulting nullity bounds the valuation of the index from below.

If $m_t(y)<t$ ever occurs, **the last such depth** contributes at least one in (8). Equations (7)–(8) therefore leave at most $n\ln n/\ln p$ roots failing at any depth. More precisely the sum over roots of the maximum shortfall $(t-m_t(y))_+$ is at most this same budget, by summing (8) from a maximizing depth onwards.

Let $A$ be the squarefree part of $D_{T_0}$. It has degree below $n$ and Mahler measure at most $\sqrt n$ since it divides a signed return. Its nonzero discriminant has log magnitude at most $2n\ln n$ by Hadamard on the Vandermonde matrix. The number of distinct repeated roots of $\overline A$ is at most the valuation of that discriminant at $p$, by the nullity of multiplication by $A'$ modulo $A$ after reduction. Discard those roots too. Since $3n\ln n/\ln p<5\ln n$, a root $y$ remains.

Exactly one irreducible factor $P$ of $D_{T_0}$ reduces to zero at $y$, and it does so simply. Every $D_t$ divides $D_{T_0}$, so the exponent of $P$ in $D_t$ equals $m_t(y)\ge t$. This proves (6). The polynomial $P$ has unit constant coefficient by dividing a return after removing its initial zeros. It cannot be cyclotomic. In fact $\varphi(q)\ge q/(1+\log_2 q)$, by ordering the distinct prime factors and bounding the $i$-th one below by $i+1$. Thus $\varphi(q)<n$ implies $q\le2n\ln n$ for large $n$, whereas a root of a reduced cyclotomic polynomial of index $q$ has order dividing $q$. This proves the lemma.

## The limiting profiles

For a monic irreducible polynomial $P$ of a nontorsion unit write $H=\ln M(P)$ and
~~~math
       u_t(P,L)=\frac{\ln|\{U\bmod P^t: U\text{ binary of width }L\}|}{L\ln2},
          \qquad u_t(P)=\lim_{L\to\infty}u_t(P,L)=\inf_{L\ge1}u_t(P,L).
~~~
The limit follows by subadditivity of the numerator under concatenation. Take $u_0=0$. The lemma gives a **single** $P$ of degree at most $n$ with
~~~math
                    s_t\ge u_t(P,n)\ge u_t(P)\qquad(t\ge1).            \tag{9}
~~~
If no return exists, use any such $P$ since $s_t=1$ for all $t\ge1$.

Put
~~~math
    z=\sqrt{1-e^{-2v}},\qquad
    I(v)=\tfrac12((1+z)\ln(1+z)+(1-z)\ln(1-z)),
                 \qquad \psi(v)=1-I(v)/\ln2.
~~~
We need two bounds
~~~math
 \begin{aligned}
       \frac{I(tH)}{\ln2}&\le u_t(P,L)
             \le\frac{tH}{\ln2}+O\left(\frac{(\deg P)t^2\ln(2L)}{L}\right)
                                     \qquad(1\le t\le L),
       \\ \frac{I(tH)}{\ln2}&\le u_t(P)\le\min(1,tH/\ln2).
 \end{aligned}                                                         \tag{10}
~~~
The upper bound is the [norm packing estimate (11)](when-the-abel-limit-commutes-with-growing-prime-size.md#a-first-derivative-with-two-sided-bounds). For the lower one use the [information bound on successive digits](which-ranks-and-angular-spacings-force-escape-at-the-next-power.md#accumulating-the-gain-in-the-ordinary-binary-word) in the full quotient by $P^t$.

Here are details for repeated roots. Replace bits by independent fair signs, preserving the partition. Use columns $v_i$ of powers in the power basis modulo $P^t$. Up to the dimension $h=t\deg P$ every sign contributes $\ln2$ to entropy. At $j\ge h$, put $G=\sum_{i<j}v_iv_i^{\mathsf T}$ and $s=v_j^{\mathsf T}G^{-1}v_j$. The least squared norm of a real monic multiple of $P^t$ of degree $j$ is $1+s$ by least squares, so $1+s\ge e^{2tH}$ by Jensen and Parseval. For the sum $S=\sum_{i\le j}\epsilon_i v_i$ and $W=v_j^{\mathsf T}(G+v_jv_j^{\mathsf T})^{-1}S$,
~~~math
          \mathbb E W^2=\mathbb E W\epsilon_j=s/(1+s).
~~~
Thus the second moment of the posterior mean of $\epsilon_j$ given $S$ is at least $1-e^{-2tH}$ by Cauchy–Schwarz. The entropy increment equals the mutual information of this sign with $S$, since conditioning gives a translate of the preceding sum. It is the expectation of the expression defining $I$ with $z$ replaced by the posterior mean. This expression is increasing and convex in the square of its argument by its power series. Jensen gives the claimed lower bound per site since log support dominates entropy.

Define
~~~math
           D(P)=\sum_{t\ge1}(1-u_t(P)),\qquad
           g_P(r)=(1-r)\sum_{t\ge1}u_t(P)r^{t-1}
                                \qquad(0\le r<1).
~~~
We have
~~~math
        D(P)\le\sum_{t\ge1}\psi(tH)
                   \le \frac{1-\tfrac12\ln2}{H}.                       \tag{11}
~~~
Indeed $\psi$ is decreasing and
~~~math
   \int_0^\infty\psi(v)\,dv
       =\frac1{\ln2}\int_0^1-\tfrac12\ln(1-z^2)\mathop{\mathrm{arctanh}}(z)\,dz
       =1-\tfrac12\ln2.
~~~
The first equality is integration by parts using $`dI=\mathop{\mathrm{arctanh}}(z)\,dz`$ and $\psi(v)=O((1+v)e^{-2v})$ at infinity. For the second the integrand before dividing by $\ln2$ is $(\ln^2(1-z)-\ln^2(1+z))/4$.

If $H\ge1$ the right side of (11) is below $3/4$. The [degree-ten example](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) has $H<0.17$, so even its first deficit exceeds $3/4$ by (10). It follows that in $\sup_P D(P)$ and $\inf_P g_P(r)$ one can restrict to $H\le1$, since $1-g_P(r)=(1-r)\sum_{t\ge1}(1-u_t(P))r^{t-1}$.

## Realizing a whole profile at every large prime

Fix $P$ as above with $H\le1$ and degree $d\le m=\lfloor5\ln n\rfloor$. The following construction works uniformly even for varying $P$. Choose a root $z$ of its reduction of degree $a\le d$ and order $r$ over the prime field. Its $a$ Frobenius conjugates are common roots of $\overline P$ and $T^r-1$. The nullity of multiplication by $T^r-1$ modulo $P$ therefore gives
~~~math
                p^a\mid\mathop{\mathrm{Res}}(P,T^r-1),\qquad
                        a\ln p\le d\ln2+rH.                           \tag{12}
~~~
The resultant is nonzero and the upper bound follows by taking the product over the roots of $P$. Keeping the factor $a$ lets us use a narrow degree interval.

If $r$ is even, put $v=z$ and $e=1$. Otherwise put $v=-z^{(r+1)/2}$ and $e=2$. In both cases $v^e=z$, the order of $v$ is even and equal to $er$, and its degree is $a$. Let $Q$ be its monic minimal polynomial over $\mathbb F_p$. Choose the smallest power of two $j\ge1$ with $aj\ge5\ln n$. Define
~~~math
                          F=Q(T^j),\qquad h=ej .
~~~
It has degree in $[5\ln n,10\ln n)$ and is squarefree since $p$ is odd and $v\ne0$. Every root has order $jer$ because raising to the power $j$ gives a root of even order $er$. By (12),
~~~math
                jer\ge j(a\ln p-d\ln2)>2n\ln n
~~~
for all sufficiently large $n$, using $j\le10\ln n$ and $5\ln2>2$. Thus $F$ belongs to the restricted family. Taking the degree-ten polynomial proves nonemptiness.

Now $F\mid\overline P(T^h)$. Split a word into its $h$ residue classes of positions modulo $h$, of lengths $L_i$ equal to $\lfloor n/h\rfloor$ or $\lceil n/h\rceil$. If the pieces agree modulo $P^t$ over the integers, the words agree modulo $F^t$ over $\mathbb F_p$. Consequently
~~~math
                    s_t\le\sum_{i\lt h}\frac{L_i}n u_t(P,L_i).            \tag{13}
~~~
For fixed $P$, this upper bound tends to $u_t(P)$ at every fixed depth.

### When every partition agrees exactly

In fact (13) is equality, with equality of the underlying partitions, if a root $\alpha$ of $P$ is not a square in $\mathbb Q(\alpha)$. This additional assumption is available in both optimizations. If $\beta^2=\alpha$ in this field, then $\beta$ is a nontorsion unit of the same degree and half the log measure. For its minimal polynomial $P_\beta$, agreement on the even and odd subwords separately modulo $P^t$ gives agreement modulo $P_\beta^t$, since $P_\beta$ divides $P(T^2)$. Hence $u_t(P_\beta,2L)\le u_t(P,L)$ at every depth, and its limiting profile is no larger. This replacement must terminate since $H_d>0$ for fixed $d$. It is never needed at a minimizer of $H_m$.

To see exactness let $R=P(T^e)$, irreducible by the nonsquare condition when $e=2$, since adjoining a square root then doubles the degree. We have $\ln M(R)=H$ and $Q\mid\overline R$. First split a signed difference into $j$ pieces by exponents modulo $j$. Reduction modulo $F^t$ is equivalent to separate reductions of these pieces modulo $Q^t$ by monic division. Let $Z$ be a nonzero piece divisible by $Q^t$ after reduction and set $`l=\mathop{\mathrm{ord}}_R Z`$. Its width is at most $L=\lceil n/j\rceil$. Then $lH\le(\ln L)/2$ by the coefficient norm. If $l<t$, the Hasse derivative $A$ of order $l$ of $Z$ is divisible by $Q$ after reduction, yet is nonzero at every root of $R$ in characteristic zero. As in (12),
~~~math
            a\ln p\le\ln|\mathop{\mathrm{Res}}(R,A)|
                \le ed(l+1)\ln L+LH=o(a\ln p).
~~~
Indeed each value of $A$ at a root $w$ has magnitude at most $L^{l+1}\max(1,|w|)^L$. The first term is polylogarithmic in $n$ by the [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing), giving $1/H\ll(\ln n)^3$. The second is $O(n/j+1)$ with $aj\ge5\ln n$. This contradiction shows $R^t\mid Z$. Splitting each piece into its $e$ residue classes proves the claimed converse at every depth.

## Taking the extrema and the limits

For either family the exact limits are
~~~math
 \boxed{\displaystyle
    \lim_{p\to\infty}D_p=\sup_P D(P),\qquad
    \lim_{p\to\infty}\min_F g_{p,F}(r)=\inf_P g_P(r)
                                      \quad(0\le r<1).}               \tag{14}
~~~
In fact (4), (5) and (9) give the upper estimate for the derivative and the lower one for the Abel expression, with errors tending to zero. For the reverse estimates fix $P$ with $H\le1$ and use (13) at every prime. Sum the first $A$ deficits for arbitrary fixed $A$, take the lower limit in $p$, then let $A\to\infty$. This gives the reverse derivative bound even when the supremum is infinite. For the Abel expression the tail after $A$ is at most $r^A$. This proves (14).

In particular (9) and (11) give $D_p\le (1-(\ln2)/2)/H_n+O(1/\ln n)$. For the lower bound in (2) take $P$ attaining $H_m$ and $K=\lfloor\ln2/H_m\rfloor$. The degree lower bound gives $K\ll(\ln n)^3$ while $L_i\gg n/\ln n$. Thus (10) and (13) give
~~~math
 \begin{aligned}
     D_p&\ge\sum_{t=1}^K(1-tH_m/\ln2)
                         -O(m K^3(\ln n)^2/n+1/\ln n)
        \\ &\ge \frac{\ln2}{2H_m}-\frac12-o(1).
 \end{aligned}
~~~
The last step follows by retaining the fractional part of $\ln2/H_m$. This proves (2).

If $`H_*>0`$, (11) gives $`1-g_P(r)\le (1-r)(1-(\ln2)/2)/H_*`$ uniformly in $P$. If $`H_*=0`$, (10) gives $g_P(r)\le H/((1-r)\ln2)$, so the infimum vanishes for every fixed $r<1$. This proves (3) and the equivalence asserted for (1).

The Abel identity in (5) uses positivity. The converse for this family comes from the simultaneous divisibility in (6) and the realization in (13). A fixed bound on (1) has yet to be proved. The estimates permit the derivative to diverge if the least positive log measures tend to zero.

## The first-order limit along every approach to the endpoint

The unscaled limit in (3) specifies an order of limits. For the first-order quotient the order restriction disappears. Define
~~~math
         A_p(r)=\min_F g_{p,F}(r),\qquad
         L_p(r)=\frac{1-A_p(r)}{1-r}\quad(0\le r<1).
~~~
For **every** choice $0\le r_p<1$ with $r_p\to1$, and every unbounded sequence of primes tending to infinity,
~~~math
   \boxed{\displaystyle
         \lim_{p\to\infty}L_p(r_p)=\lim_{p\to\infty}D_p
                                =\sup_P D(P)\ \in [0,+\infty].}        \tag{15}
~~~
In particular a single finite upper bound on $L_p(r_p)$ along any such sequence suffices for uniform exponential growth. For boundedness it does not matter how fast $r_p$ tends to one.

Indeed (5) gives
~~~math
           L_p(r)=\max_F\sum_{t\ge1}(1-b_t)r^{t-1}\le D_p .
~~~
Each summand is nonnegative. For any fixed $r<1$, eventually $L_p(r_p)\ge L_p(r)$. By (14) the latter tends to $\sup_P\sum_{t\ge1}(1-u_t(P))r^{t-1}$. Letting $r$ increase to one gives $\sup_P D(P)$ by monotone convergence for each $P$ and taking the supremum. The upper bound and (14) prove (15), including the divergent case.

For absolute error, uniformly on $0\le r<1$,
~~~math
        0\le D_p-L_p(r)
                 \ll \frac1{\ln n}+\frac{1-r}{H_n^2}.                 \tag{16}
~~~
Choose an $F$ attaining $D_p$. Replacing the $b_t$ by $s_t$ in its two sums costs $O(1/\ln n)$ in total by (4). By (9) and (10), $1-s_t\le\psi(tH_n)$. Using $1-r^{t-1}\le (t-1)(1-r)$, the remaining difference is at most
~~~math
            (1-r)\sum_{t\ge1}(t-1)\psi(tH_n)
               \le\frac{1-r}{H_n^2}\int_0^\infty v\psi(v)\,dv ,
~~~
by integrating over the intervals $[(t-1)H_n,tH_n]$. The integral is finite by the decay used in (11). This proves (16).

For example take $r_p=1-1/\lceil\ln n\rceil^6$. Then (16) is $O(1/\ln n+1/(\ln\ln n)^6)=o(1)$ by the [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing). Thus a single interior value recovers the extremal derivative to vanishing absolute error even if the latter grows without bound. The outstanding estimate is
~~~math
                1-A_p(r_p)\le C(1-r_p)
~~~
with one absolute $C$ at infinitely many primes. Merely showing $A_p(r_p)\to1$ at this particular radius would be insufficient. It follows already from $L_p(r_p)\le D_p\ll 1/H_n$.
