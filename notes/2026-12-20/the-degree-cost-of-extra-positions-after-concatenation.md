# The degree cost of extra positions after concatenation

Write $n=\lceil\log_2 p\rceil$ for an odd prime $p$. Let $x\in\mathbb F_p^\times$ have order at least $n$, let $A_m$ count the distinct subset sums of $1,x,\ldots,x^{m-1}$ and put $S_m=\ln A_m$. The empty sum counts once. The elementary concatenation bound is $A_{Ln}\le A_n^L$.

We prove a gain valid at every prime. The number of **extra** positions controls the degree needed to explain any violation, even when the original width is arbitrarily large. This also gives a separation between units with and without conjugates on the unit circle.

## A bound for all extra lengths at once

Take integers $L\ge L_0$ and $1\le t\le n$ with $L_0$ a sufficiently large absolute constant. Put $a=S_n/n$. We need only consider $LS_n<\ln p$, since otherwise $A_{Ln+t}\le p\le A_n^L$.

**Theorem.** There is one monic integral polynomial $F$ with unit constant term and $F(x)=0\bmod p$, independent of $t$. Put $D=\deg F$, $H=\ln M(F)$ and $X=S_n-nH$. We have

~~~math
 \begin{aligned}
          0\lt H&\lt a<(\ln2)/L,\qquad X\gg D\ln(1/a),
       \\ S_{Ln+t}-LS_n&\le tH-(L-C)X
 \end{aligned} \tag{1}
~~~

with an absolute $C$. Every irreducible factor of $F$ vanishing at $x$ modulo $p$ is nontorsion. We call any such factor $P$ and put $d=\deg P$, $h=\ln M(P)$.

In particular if $A_{Ln+t}>A_n^L$, then

~~~math
       \boxed{\displaystyle
          X<\frac{2tH}{L},\qquad
          D\ll\frac{tH}{L\ln(1/H)}
             \ll\frac{t}{L^2\ln L}.}                                 \tag{2}
~~~

The degree of the factor at the multiplier satisfies the stronger estimate

~~~math
       \boxed{\displaystyle
          d\ll\frac{tH^{4/3}}{L\ln(1/H)}
             \ll\frac{t}{L^{7/3}\ln L}.}                             \tag{3}
~~~

Moreover $H=h$ if $t\le n/(\ln n)^4$. Writing $b$ for the number of conjugates of a root of $P$ on the unit circle, counted with both members of each complex pair, every violation satisfies

~~~math
               b\ln(n/D)\ll\frac{tH}{L}.                             \tag{4}
~~~

All implied constants are absolute.

### Consequence for every multiplier

For every sufficiently large $t\le n$ we obtain

~~~math
          \boxed{\displaystyle
         L\ge \left(\frac{4\ln2}{9}+o(1)\right)
                       \left(\frac{\ln t}{\ln\ln t}\right)^3
             \quad\Longrightarrow\quad A_{Ln+t}\le A_n^L .}          \tag{5}
~~~

Here the threshold means that any fixed positive addition to the leading constant suffices for all sufficiently large $t$, uniformly in $n,p,x$. Indeed a violation would give a nontorsion unit of degree $d\ll t$ with $0<h<(\ln2)/L$. As $L\to\infty$ the degrees must tend to infinity by finiteness at bounded degree and measure. The [asymptotic Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives $h\ge(9/4-o(1))(\ln\ln t/\ln t)^3$, proving (5).

Thus at any fixed $L\ge L_0$ the number of extra positions guaranteed **at every prime** is at least $c L^{7/3}\ln L$ for a sufficiently small absolute $c$ and sufficiently large $n$ in terms of $L$, by (3) and $d\ge1$. Inverting (5) improves this for large $L$ to

~~~math
            t\le\exp\big(c_1 L^{1/3}\ln L\big),\qquad
            c_1<\frac13\left(\frac9{4\ln2}\right)^{1/3},              \tag{6}
~~~

always with $t\le n$. For positive $c_1$ use (5) at the upper endpoint or at $n$, whichever is smaller, and monotonicity. Bounded values of $t$ are covered by (2) for large $L$.

For the [two-count test](how-many-extra-positions-fit-under-the-concatenation-bound.md#a-sharp-threshold-for-two-counts) take $t=\lceil\ln n\ln\ln\ln n\rceil$ at large $n$. This gives (1) of that test for every eligible input as soon as

~~~math
        L\ge\left(\frac{4\ln2}{9}+o(1)\right)
                         \left(\frac{\ln\ln n}{\ln\ln\ln n}\right)^3.
~~~

The open issue is whether **one fixed** $L$ suffices for this choice of $t$. The reduction from $\ln n$ to $\ln\ln n$ in the sufficient block count uses (2). It does not give a corresponding improvement for the Mahler measure itself.

## Proof of the extra-length bound

Use the [polynomial in (4) of the joint-cost estimate](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#choosing-the-polynomial). Its hypotheses hold because $a<(\ln2)/L$ and $L_0$ is large. For a monic polynomial $Q$ let $E_Q(v)$ denote the log covolume of the first $v$ coefficient shifts of $Q$ minus $v\ln M(Q)$. It is nonnegative and nondecreasing by orthogonalization and Jensen. The cited estimate gives

~~~math
                   E_F(n)+D\ln(1/a)\ll X .                            \tag{7}
~~~

The polynomial degree is bounded by the codimension used there. To check the nontorsion assertion, recall that $F$ divides every row of a nonzero modular minimizing lattice at width $n$ and threshold $\sigma\le192a$. Its log determinant per rank is at most $\sigma$, by comparison with the zero lattice. If a factor vanishing at $x$ were cyclotomic of conductor $q$, then $x^q=1$, so $q\ge n$. Each row would be a relation on $n$ distinct powers of a primitive $`q`$th root of unity. The [cycle determinant bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) gives log determinant per rank greater than $(\ln2)/3$, impossible for large $L_0$. In particular $H>0$.

By (7), $D\ll n/(L\ln L)$. At $w=Ln+t$ the [Tauberian comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) yields

~~~math
        E_F(w)\ll(E_F(n)+D)\frac{\ln(w/D)}{\ln(n/D)}
                 \ll X .                                               \tag{8}
~~~

Indeed $n/D\gg L\ln L$ and $w/n\le L+1$. The comparison is stated for a variational quantity between $E_F(v)$ and $E_F(v)+D/2$, which is why the degree error occurs only once.

The remainder modulo $F$ determines the reading at $x$. The [upper bound on the number of binary remainders (8)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) therefore gives

~~~math
      S_w\le wH+2E_F(w-D)
              +O\big(D(1+H+\ln(1+E_F(w-D)/D))\big)
           \le wH+C X .
~~~

Subtract $L S_n=LnH+LX$ to obtain (1). In a violation $X<tH/(L-C)\le 2tH/L$ after increasing $L_0$. Thus $H<a=H+X/n\le (1+2/L)H$. Substituting in (7) proves (2). The [radial bound (7)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) at width $n$ gives

~~~math
       b\ln(n/D)\le 2E_F(n-D)+O(D(1+H))\ll X ,
~~~

by keeping just the indicated unit-circle roots. This proves (4).

## The degree of the factor at the multiplier

Write $\ell=\ln(1/H)$ and take $v=\lfloor c d H^{-4/3}\ell\rfloor$ with an absolute $c>0$ to be chosen small. The [fourth-root determinant bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) applies to the whole multiple $F$ of $P$, even if it has several nontorsion factors. It gives

~~~math
    D+E_F(v)+vH\gg d(v/d)^{1/4}(\ln(v/d))^{3/4}
                     \gg c^{1/4}d H^{-1/3}\ell .
~~~

Here $L_0$ can be taken sufficiently large after fixing $c$, so $\ln(v/d)\ge\ell$ and the implied constants are absolute. Choose $c$ small enough to absorb $vH\le c d H^{-1/3}\ell$ on the left. If $v\le n$, then $E_F(v)\le E_F(n)$. Otherwise the same comparison as (8) gives $E_F(v)\ll E_F(n)+D$, since $v/D\le cH^{-4/3}\ell$ and $n/D\gg L\ell/H$ by (2). Thus

~~~math
                d H^{-1/3}\ell\ll X<2tH/L ,
~~~

which proves (3) over the full range.

If $t\le n/(\ln n)^4$, the elementary packing bound in the [proof for a fixed unit](how-many-extra-positions-fit-under-the-concatenation-bound.md#from-a-unit-to-violations) at a root of $P$ gives $S_n\le nh+d\ln(1+2n)$. Hence $0\le H-h\le d\ln(1+2n)/n\ll1/(\ln n)^3$. Any further nontorsion factor, including a second copy of $P$, would contribute at least a constant times $(\ln\ln n/\ln n)^3$ by the degree bound used in (5). Therefore $H=h$.

## Counting exceptions at a single prime

Let $B(p,L,t)$ count eligible multipliers with $A_{Ln+t}>A_n^L$. Then for $1\le t\le n$,

~~~math
 \boxed{\displaystyle
    \ln(1+B(p,L,t))\ll\frac{t}{L^3\ln L\ln(2+t)}.}                    \tag{9}
~~~

In fact (3) sharpens this throughout $1\le t\le n$ to

~~~math
 \boxed{\displaystyle
    \ln(1+B(p,L,t))\ll\frac{t}{L^{10/3}\ln L\ln(2+t)}.}              \tag{10}
~~~

Indeed take all monic irreducible nontorsion unit polynomials with log measure below $(\ln2)/L$ and degree within (2) or (3), respectively. Write $d_0$ for the corresponding degree cutoff. At a prime each polynomial has at most its degree in roots. The [linear height counting theorem (1)](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) bounds the logarithm of one plus the sum of their degrees by $O(d_0/(L\ln(2d_0)))$ for $d_0\ge2$. If violations exist then $L\ll(\ln(2+t))^3$ by (5), so $\ln(2d_0)\asymp\ln(2+t)$, giving both claims. This is one list for all primes of the same bit length.

In particular with $t=\lceil\ln n\ln\ln\ln n\rceil$ the exceptional count is $n^{o(1)}$ at **every** prime for each sufficiently large fixed $L$. This improves the previous $p^{o(1)}$ bound. On the other hand, at any fixed unit strictly below the threshold, the [converse (3)](how-many-extra-positions-fit-under-the-concatenation-bound.md#from-a-unit-to-violations) still gives violations for this choice of $t$.

## Separating the hyperbolic case

Call a unit hyperbolic if no conjugate has modulus one. For a sufficiently small absolute $c>0$, every violation with

~~~math
                        1\le t\le c L^2\ln n
~~~

gives a hyperbolic unit reducing to $x$ and having log measure below $(\ln2)/L$. Indeed by (2) we have $D=O(c\ln n/\ln L)$, so $\ln(n/D)\ge(\ln n)/2$ eventually. Equation (4) now gives $b\ll c$, hence $b=0$.

Conversely fix $L\ge L_0$ and any $t(n)\to\infty$ in this range. Any hyperbolic unit below that threshold forces violations at a fixed positive proportion of primes of every sufficiently large bit length. This follows from the [crossing at a fixed unit (4)](how-many-extra-positions-fit-under-the-concatenation-bound.md#when-the-extra-positions-first-exceed-the-bound-at-a-fixed-unit), since $H<(\ln2)/L<1/400$ and $b=0$ in that formula.

Thus for these shorter extensions the uniform inequality is equivalent to the threshold on hyperbolic units alone. Extending the test to $t/\ln n\to\infty$ detects all signatures.

## A short signed relation forced by a violation

One can also force an actual binary collision in the prime field, including in the range where (3) might produce a polynomial with large coefficients. For $f\le n/2$ let $M$ be a random subset of $0,\ldots,f-1$ with each site included independently with probability $1/2$. Write $A(M)$ for the number of distinct subset sums on these sites and $W_f=\ln\mathbb E A(M)$. For all inputs,

~~~math
        S_{Ln+t}\le L S_n-(L-1)W_f+S_{(L-1)f+t}.                      \tag{11}
~~~

Indeed arrange $L$ successive windows of length $n$ with overlap $f$ between neighbors. Distinct overlaps are disjoint. For each distinct reading of the joined word fix one binary representative. At each overlap supply a second, independent uniform word of $f$ bits. Distribute the two bits at every shared site between its two windows in either order. Given the auxiliary words, the tuple of window readings determines the original joined reading by adding with the window offsets and subtracting the auxiliary contributions.

Within an overlap the sites where the words disagree form a fair mask $M$. The number of possible contributions to the left window is $A(M)$, since the equal bits are fixed. Distinct choices of these contributions in the successive overlaps give distinct tuples. Read from the left, recovering each left contribution and hence also its complement on the right. Therefore the number of tuples available, $A_n^L$, bounds the number of joined readings times $(\mathbb E A(M))^{L-1}$ after averaging over the auxiliary words. Appending the remaining $(L-1)f+t$ sites proves (11).

In a violation of the concatenation test, the proof of (8) gives $S_j\le jH+C X$ simultaneously for $D\le j\le Ln+t$ by monotonicity of $E_F$. Since $D<t$ by (2), we can apply this with $j=(L-1)f+t$. Then (11) and $X<2tH/L$ imply

~~~math
          W_f\lt fH+(1+O(1/L))\frac{tH}{L-1}.
~~~

Let $r$ be the least degree of a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ vanishing at $x$. It exists with $r<n$ because $2^n>p$. The first $r$ positions have $2^r$ different readings, so $r\le S_n/\ln2<n/L$. In particular $f=r$ is allowed and $W_r=r\ln(3/2)$. We obtain

~~~math
         \boxed{\displaystyle
              r\le\left(\frac{\ln2}{\ln(3/2)}+O(1/L)\right)
                                    \frac{t}{L^2}.}                   \tag{12}
~~~

For $t\le n/(\ln n)^4$, each such shortest polynomial vanishes also at the root of $P$ in characteristic zero. Otherwise its absolute norm would be divisible by $p$ and at most $(r+1)^d e^{rh}<p$ for large $n$, using (3) and (12).
