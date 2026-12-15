# The shortest recurrence that bounds the exceptional degrees

Fix a rational $T>1$. At degree $d$ mark each admissible polynomial $P$ with $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)\le T^2$. Each degree has a finite, computable list. Let $a_d$ be the number of marked polynomials, or simply one if there is a mark and zero otherwise. The following ordinary generating function counts multisets by total degree:
```math
             E_T(z)=\sum_{n\ge0}e_n z^n
                  =\prod_{d\ge1}(1-z^d)^{-a_d}.
```
With the first convention each marked irreducible is an available part of size $d$; equivalently one counts monic products of the marked irreducibles. With the second, only the degrees are parts. Both conventions give **exactly the same shortest recurrence span**. These products test their individual irreducible factors. [Degree list and exact Gram tests](what-is-finite-in-the-determinant-gap.md) · [A different count testing the determinant of the whole product](reading-the-degree-cutoff-from-a-determinant-count.md)

An eventual polynomial-coefficient recurrence of span $s$ means that $\sum_{j=0}^s q_j(n)e_{n+j}=0$ for all sufficiently large integers $n$, with $q_j\in\mathbb Q[n]$ and the two endpoint polynomials nonzero. Intermediate shifts may be absent. **A proof that such a recurrence exists gives a degree cutoff $s$**, independently of its starting index and the degrees of the $q_j$. More precisely, if there are finitely many marked degrees, the least possible span is
```math
      m=\deg L,\qquad
      L(z)=\mathop{\mathrm{lcm}}_{d:a_d>0}(1-z^d),\quad L(0)=1.       \tag{1}
```
For infinitely many marked degrees no such recurrence exists. For the empty set take $L=1$, $m=0$. The least span among constant-coefficient recurrences in the finite case is $\sum_d d a_d$.

## The exact doubling limit counts all marked roots

Here take $a_d$ to count polynomials. Give each marked polynomial of degree $d$ one distinguishable part of weight $d$ for each of its $d$ roots. Write $C(N)$ for the number of multisets of these parts with total weight at most $N$, including the empty multiset. Its ordinary generating function by exact weight is
```math
       G_T(z)=\prod_{d\ge1}(1-z^d)^{-d a_d},\qquad
       C(N)=\sum_{n=0}^N[z^n]G_T(z),\qquad J=\sum_{d\ge1}d a_d .
```
Both the coefficient count and the real-radius quotient have an **unconditional limit** in the extended reals:
```math
       \lim_{N\to\infty}\frac{C(2N)}{C(N)}
       =\lim_{r\uparrow1}\frac{G_T(r)}{G_T(r^2)}
       =2^J .
```
In particular, infinitely many marks force the doubling ratio to tend to infinity along every sequence of widths. The real-radius identity follows from $G_T(r)/G_T(r^2)=\prod_d(1+r^d)^{d a_d}$ by monotone convergence. Both products at fixed $0<r<1$ converge by the subexponential census cited below.

For the count, select any $s\ge1$ distinguishable parts with weights $w_1,\ldots,w_s$, put $W=\sum_i w_i$, and let $H(t)$ count multisets of just these parts with weight at most $t$. The nonnegative simplex of weight at most $t$ lies in the union of unit cubes based at the counted lattice points, by coordinatewise flooring. This union lies in the simplex of weight at most $t+W$. Volumes therefore give
```math
  \frac{t^s}{s!\prod_i w_i}\le H(t)\le
  \frac{(t+W)^s}{s!\prod_i w_i}\qquad(t\ge0).
```
Fix a multiset of the remaining parts of weight $v\le N$. If $N\ge W$, its possible completions satisfy
```math
 \frac{H(2N-v)}{H(N-v)}
 \ge\left(\frac{2N-v}{N-v+W}\right)^s
 \ge\left(\frac{2N}{N+W}\right)^s .
```
Summing over these remaining multisets gives the same lower bound for $C(2N)/C(N)$. Thus its limit inferior is at least $2^s$ for every available finite selection. If $J=\infty$, this proves divergence. If $0<J<\infty$, select all $J$ parts and apply the two simplex bounds directly to $H(2N)/H(N)$ to get the matching upper limit $2^J$. If $J=0$, then $C(N)=1$.

On the full admissible list, $P(T)$ and $P(-T)$ are distinct: an even polynomial would have two roots with quotient $-1$. Reflection preserves admissibility, and conjugating each Gram matrix by the diagonal sign matrix preserves its determinant. Thus a mark of degree $d$ contributes at least $2d$ to $J$. Any proved finite bound $K$ for the limit inferior of either quotient gives the explicit degree cutoff $\lfloor (\log_2 K)/2\rfloor$, even if the bound comes from a single unbounded subsequence. At $T=6/5$ the exact census through degree 55 leaves only the degree-ten and degree-eighteen measure candidates and their reflections, and all four have $R(P)>36/25$. The unrestricted limit at this threshold is therefore either $1$ or at least $2^{112}$. A limit inferior strictly below $2^{112}$ would exclude every mark. The unrestricted upper estimate is open. [Exact measure census through degree 55](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Exact Gram comparisons](reading-the-degree-cutoff-from-a-determinant-count.md#an-exact-evaluation-on-an-infinite-family)

## Why every marked degree is at most the span

The integer series converges in $|z|<1$. For degree indicators this follows directly from convergence of $\sum_d |z|^d/(1-|z|^d)$. For polynomial counts one uses $a_d=\exp(o(d))$ as an upper bound: a marked polynomial satisfies $M(P)\le\sqrt{R(P)}\le T$, and the fixed-measure census is subexponential. If at least one degree is marked, the series has radius one, as its coefficient is positive at every multiple of that degree. [Subexponential bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Let $`\theta=z\,d/dz`$ and $t=\max_j\deg q_j$, omitting zero coefficients. Summing a proved recurrence after multiplication by $z^{n+s}$ gives
```math
        \sum_{j=0}^s z^{s-j}q_j(\theta-j)E_T(z)=V(z),\qquad
        A(z)=\sum_{\deg q_j=t}\mathop{\mathrm{lc}}(q_j)z^{s-j} .        \tag{2}
```
Here $V$ is a polynomial accounting for initial terms. The coefficient of the derivative of order $t$ is $z^tA(z)$. Distinct shifts give distinct exponents, so $A\ne0$ and $\deg A\le s$. For $t>0$ the equation gives analytic continuation through each nonzero ordinary boundary point where $A\ne0$; for $t=0$ it already gives a rational function. By the Pólya–Carlson theorem an integer series of radius one is rational or has the unit circle as a natural boundary. Thus $E_T$ must be rational. [Pólya–Carlson theorem](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf)

Infinitely many marked degrees would contradict rationality: for any $k$ choose $k+1$ distinct marked degrees and retain just one factor from each on the positive radius. Their product grows as a positive constant times $(1-r)^{-k-1}$ when $r\uparrow1$, which exceeds the growth of a rational function with pole order $k$. Thus the product is finite. Its numerator is one, so **every** $d$-th root of unity is a pole for each marked $d$. All these poles must be zeros of $A$. Consequently
```math
                       1-z^d\mid A(z)\quad(a_d>0),\qquad
                       L\mid A,\qquad d\le m\le s.                  \tag{3}
```
If the recurrence itself is given, only degrees with $1-z^d\mid A$ need checking, which can be a much shorter list than $d\le s$.

For the converse, if the product is finite then
```math
 L\,\theta E_T=U E_T,\qquad U(z)=\sum_{a_d>0} a_d d z^d\frac{L(z)}{1-z^d},
                  \qquad\deg U\le m .
```
Coefficient extraction gives a recurrence of span at most $m$, with coefficients of degree at most one in the index. Together with (3) this proves optimality even among recurrences of arbitrary polynomial degree. For constant coefficients the derivative order in (2) is zero, so the entire reduced denominator must divide $A$, including multiplicities. Multiplication by that denominator supplies the matching recurrence of span $\sum_d d a_d$.

## A direct sum over the divisors of one degree

The same optimal span can be tested with the simpler input sequence
```math
 b_n=\sum_{d\mid n}d a_d,\qquad
 B(z)=\sum_{n\ge1}b_n z^n=zE_T'(z)/E_T(z).
```
Computing $b_n$ needs just the marked counts at divisors of $n$. For a nonempty set of marks, its integer series has radius one by the same subexponential bound and positivity at all multiples of any marked degree. If $b_n$ satisfies an eventual polynomial-coefficient recurrence, (2) and Pólya–Carlson applied to $B$ make $B$ rational. In turn $z E_T'=B E_T$ is a first-order differential equation with rational coefficients, so $E_T$ continues through ordinary points of the unit circle. The preceding argument makes $E_T$ rational and the set of marked degrees finite.

In the finite case $B(z)=\sum_d d a_d z^d/(1-z^d)$ has reduced denominator exactly $L$. At a $d$-th root of unity $\zeta$, the residue contributed by that summand is $-a_d\zeta$. All contributing residues have the same direction and their sum is nonzero. Thus the least eventual recurrence span of $b_n$ equals $\deg L$ both for constant and for arbitrary polynomial coefficients: the reduced denominator gives the constant-coefficient upper bound, and its distinct poles give the lower bound through (2). In particular a proved recurrence of span $s$ for this direct divisor sum also bounds every marked degree by $s$.

## An exact span of 26 and a last degree of 18

For all noncyclotomic factors of $`X^nB\pm B^*`$ with $n\ge3$ and $B$ any Pisot minimal polynomial, the two marks at $T=61/50$ are distinct Salem polynomials, one of degree 10 and one of degree 18. Each is admissible: its unique exterior conjugate rules out a root-of-unity quotient of distinct conjugates by Galois conjugation. The exact census is over all seeds, shifts and both signs. [Exhaustive Gram census and verifier](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

Here $E_T=1/((1-z^{10})(1-z^{18}))$. For this family as listed, counting one part per root gives the doubling limit $2^{10+18}=2^{28}$. The common factor of the two denominator factors of $E_T$ is $1-z^2$, whence $m=10+18-2=26$. The shortest constant-coefficient recurrence has span 28. The optimal polynomial-coefficient recurrence uses only even shifts: writing $L_j=[z^j]L$ and $U_j=[z^j]U$, its terms are $((n-j)L_j-U_j)e_{n-j}$. Formula (3) for this recurrence permits only divisors of 10 or 18, leaving just degrees 10 and 18 in the admissible even range from eight. The following exact check compares this recurrence with a direct count of solutions of $10i+18j=n$.

```gp
{
D=(1-x^10)*(1-x^18); L=D/(1-x^2);
U=10*x^10*L/(1-x^10)+18*x^18*L/(1-x^18);
if(poldegree(L)!=26||poldegree(D)!=28||L*deriv(D)*x+U*D!=0,error("operator"));
N=300; V=vector(N+1,n,sum(j=0,(n-1)\18,(n-1-18*j)%10==0));
for(n=26,N,if(sum(j=0,26,((n-j)*polcoef(L,j)-polcoef(U,j))*V[n-j+1])!=0,error("recurrence",n)));
forstep(j=1,25,2,if(polcoef(L,j)||polcoef(U,j),error("odd shift",j)));
V=vector(N+1,i,if(i==1,0,10*((i-1)%10==0)+18*((i-1)%18==0)));
for(n=27,N,if(sum(j=0,26,polcoef(L,j)*V[n-j+1]),error("divisor sums",n)));
if(select(d->L%(1-x^d)==0,[8,10,12,14,16,18,20,22,24,26])!=[10,18],error("degrees"));
}
```

For the unrestricted list, an eventual recurrence of any **proved** finite span for some $T>1$ would complete the reduction to a finite computation. Beyond the span all ratios would exceed $T^2$, and the finitely many earlier exceptions have exact ratios strictly greater than one. No such unrestricted recurrence is established. Agreement through any numerical prefix cannot supply one: adjoining a part of size $N$ beyond that prefix leaves every coefficient inspected there unchanged and forces any eventual recurrence to have span at least $N$. This illustrates the limitation of fitting a recurrence without asserting the presence of a later determinant exception.
