# Residual root pools and the tail of the rank series

At a fixed prime, a common list of roots can capture only a small part of the [rank series (9)](how-often-powered-relations-can-satisfy-a-polynomial-equation-at-the-original-prime.md#a-convergent-rank-series-and-its-missing-mass) at ranks near the [degree threshold](exposed-degree-records-and-the-tauberian-threshold.md#degree-records). The polynomials contributing to this series can have different degrees and can come from different prime fields. We first replace each polynomial $P$ by $P(X^u)$ to bring all degrees to a common scale. This leaves its Mahler measure unchanged. We allow a separate choice of $u$ for each polynomial, including a choice made after seeing the common list.

Write

~~~math
     L(x)=\frac{(\ln\ln x)^3}{(\ln x)^3},\qquad
     \Lambda(x)=\frac{L(x)}{\ln x}.
~~~

Use these functions only at large arguments. Fix a prime $\ell$, constants $C\ge 1$, $\eta>0$ and a large starting index $A$. For each

~~~math
                  X=A,\ A^2,\ A^4,\ A^8,\ldots
~~~

choose any multiset $`U_X`$ of at most $CX$ elements of $`\overline{\mathbb F}_\ell`$. In the shell $`\sqrt X<d\le X`$ say that $P$ of degree $d$ meets the list if for **some** positive integer $u$,

~~~math
     X\le ud\le 3X,\qquad \ell\nmid u,\qquad
     |\mathop{\mathrm{roots}}(P(T^u)\bmod\ell)\cap U_X|\ge\eta X .       \tag{1}
~~~

Multisets intersect by taking the minimum of the two multiplicities. There is always an admissible $u$ for the first two conditions, by using one of the two consecutive integers starting at $\lceil X/d\rceil$.

Use the notation $`b_j,\rho,z,\widehat W_j`$ of the rank series. In particular $z=4(\rho-1)/(2j+1)$. For any $B\ge1$ keep only the integrands for which the selected polynomial is a strict degree record meeting (1), and

~~~math
                             z\le B\Lambda(j).                         \tag{2}
~~~

For $d\le\sqrt A$ waive (1). Give the other vectors integrand zero without renormalizing, and denote the new coefficients by $`b'_j`$.

**Theorem.** Uniformly in the lists, the selections in the rank experiment and $B\ge1$,

~~~math
  \boxed{\begin{aligned}
        \sum_{j\ge A}\frac{b'_j}{j}
             &\ll \frac{B\widehat W_A}{(\ln\ln A)^2},
        \\ \sum_{j\ge A}\frac{b'_j}{j\widehat W_j}
             &\ll \frac{B}{\ln\ln A}.
  \end{aligned}}                                                      \tag{3}
~~~

The constants may depend on $\ell,C,\eta$. Each list is common to its shell but can be chosen using the full distribution of the vectors.

If uniform exponential growth fails, the full first tail is asymptotic to $`\widehat W_A`$ by the rank formula. Thus even at $B=\epsilon(\ln\ln A)^2$ the portion in (3) is $O(\epsilon)$ of that tail. If all ranks obey (2) with bounded $B$, almost all the mass must avoid the prescribed lists. Below we show that a finite upper limit in the exposed degree test implies this bounded rank condition outside a negligible exception. We do not know how to force concentration on a common list.

## A discriminant bound with several primes

Let $`P_i`$ for $1\le i\le M$ be monic irreducible polynomials of nontorsion algebraic units, of **distinct degrees** $`d_i`$, with no root-of-unity quotient between distinct conjugates. These properties hold for a choice of one polynomial at each [strict record degree](../2026-12-22/the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). Put

~~~math
  A_i(T)=P_i(T^{u_i}),\qquad u_i d_i\le D,\qquad
  H_i=\ln M(P_i)\le h,\qquad
  g_\ell(i,j)=\deg\gcd(A_i\bmod\ell,A_j\bmod\ell).
~~~

Here $`M(P_i)`$ denotes Mahler measure. Let $R$ be any positive integer coprime to all $`u_i`$. Write $K$ for its number of divisors, $\sigma(R)$ for their sum and $`k_\ell=1+v_\ell(R)`$. Then

~~~math
\boxed{\begin{aligned}
 &\sum_{i\ne j}\ln|\mathop{\mathrm{Res}}(A_i,A_j)|
  +\sum_{\ell\mid R}\frac{k_\ell^2-1}{3}(\ln\ell)\sum_{i,j}g_\ell(i,j)
 \\ &\hspace{28mm}\le MD\big(\ln(MKD)+2Mh\sigma(R)\big).
\end{aligned}}                                                       \tag{4}
~~~

Prime sums run over primes. Both pair sums are ordered. In particular the second sum includes the full degrees on the diagonal. The first sum on its own dominates $`\sum_\ell(\ln\ell)\sum_{i\ne j}g_\ell(i,j)`$.

Write $F^{[t]}$ for the monic polynomial on the $`t`$th powers of the roots of a monic polynomial $F$, counting multiplicity. For $t\mid R$ the equality

~~~math
                      A_i^{[t]}(T)=P_i^{[t]}(T^{u_i})
~~~

follows from $`\gcd(t,u_i)=1`$. The $MK$ lists of roots are simple and pairwise disjoint. Indeed the degrees of the original roots are preserved under every positive power. A shared root between two lists would, on raising to $`u_i u_j`$, give equal powers of conjugates of $`P_i`$ and $`P_j`$, so $`d_i=d_j`$ and $i=j$. Then the powers $t$ agree by their positive heights.

We record the divisibility used for pairs of different divisors of $R$. If monic integer $F,G$ have common factor of degree $g$ modulo $\ell$, and $a,b\ge0$, then

~~~math
 v_\ell\mathop{\mathrm{Res}}(F^{[\ell^a]},G^{[\ell^b]})
                       \ge (1+\min(a,b))g .                          \tag{5}
~~~

This remains true at repeated residual roots. To see it, the operation on coefficients $F\mapsto F^{[\ell]}$ is an integral polynomial map reducing **as a polynomial map** to coordinatewise $`\ell`$th powers. Indeed this follows by expanding elementary symmetric functions in independent roots and using their algebraic independence as generators of the symmetric polynomial ring. Consequently congruence of two inputs modulo $\ell^c$ for $c\ge1$ gives congruence of the outputs modulo $\ell^{c+1}$, by the binomial formula. Also $F^{[\ell]}\equiv F\bmod\ell$ for integer inputs.

Lift the common monic factor to $J$ and the complementary factors to $U,V$. Thus $F\equiv JU$, $G\equiv JV$ modulo $\ell$. For $a\le b$, modulo $\ell^{a+1}$ the two powered polynomials agree with $J^{[\ell^a]}U^{[\ell^a]}$ and $J^{[\ell^a]}V^{[\ell^b]}$ respectively, since $J^{[\ell^b]}\equiv J^{[\ell^a]}$ at this precision. The Sylvester matrix for these replacements has a rank deficiency of at least $g$ over the rationals. Expand the determinant by columns after adding back the error. Each nonzero term must use at least $g$ error columns, proving (5).

For a fixed $\ell\mid R$, pair $t=m\ell^a$, $t'=m\ell^b$ with $a\ne b$ and $m\mid R$ prime to $\ell$. The common factor of $`A_i,A_j`$ modulo $\ell$ gives a common factor of the same degree after powering by $m$, since powering respects products even with multiplicities. Apply (5) to the resulting polynomials. There are $`K/k_\ell`$ choices of $m$, and

~~~math
       \sum_{0\le a,b\lt k,\ a\ne b}(1+\min(a,b))
                =\sum_{r=1}^k r(r-1)=k(k^2-1)/3 .
~~~

The pairs for distinct primes are disjoint. At equal divisors $t=t'$ and $i\ne j$, the powered resultant is divisible by $`\mathop{\mathrm{Res}}(A_i,A_j)`$ since $x^t-y^t$ is divisible by $x-y$ and the product of the quotients is a rational algebraic integer.

Thus the log absolute discriminant of the product of all $MK$ polynomials is at least $K$ times the left side of (4). The product has degree at most $MKD$ and log measure at most $Mh\sigma(R)$. Hadamard on the Vandermonde matrix, bounding a row at $x$ by $`\sqrt{MKD}\max(1,|x|)^{MKD-1}`$, proves (4) after division by $K$.

## Counting the degrees that can meet a list

For a fixed $X$, take one meeting polynomial per distinct strict degree in the shell, requiring also $`H_i\le h=(\ln X)^{-2}`$, or more generally a fixed constant times this bound. Choose a witnessing $`u_i`$ for each. Number the different copies of each root in $`U_X`$ from one upwards. Each polynomial occupies the initial slots of a root up to its multiplicity or the number of available slots, whichever is smaller. By Cauchy–Schwarz on the occupancy counts,

~~~math
                  \sum_{i,j}g_\ell(i,j)\ge\eta^2 M^2 X/C .
~~~

In (4) put $D=3X$, $R=\ell^{k-1}$ with $k=1+\lfloor\ln(1/h)/\ln\ell\rfloor$. Then $h\sigma(R)\le2$ and $`k\asymp_\ell\ln\ln X`$. Since $M\le X$, absorbing the term $O(M^2 X)$ gives

~~~math
          \boxed{\displaystyle M\ll \frac{\ln X}{(\ln\ln X)^2}.}     \tag{6}
~~~

The same estimate holds with the occupancy hypothesis replaced by $`\sum_{i,j}g_\ell(i,j)\gg M^2 X`$, without requiring a common divisor. More generally at $h\to0$ the denominator becomes $(\ln(1/h))^2$ when $\ln k=O(\ln X)$.

For simultaneous lists at several primes one can instead put $`w_\ell=(k_\ell^2-1)(\ln\ell)/3`$ and $`W=\sum_{\ell\mid R}w_\ell`$. With the same $`u_i`$ across the primes, coprime to $R$, require total weighted list size at most $CXW$ and weighted occupancy at least $\eta XW$ for each polynomial. Weighted Cauchy–Schwarz gives $`\sum_\ell w_\ell\sum_{i,j}g_\ell(i,j)\ge\eta^2 M^2 XW/C`$. Thus $M\ll\ln(MKD)/W$ whenever $h\sigma(R)=o(W)$ and $D=O(X)$. This also gives (6) if $W\gg(\ln\ln X)^2$ and $K\le X^{O(1)}$.

## Charging a degree to the rank series

Use the [probability and cost estimates (5)–(8)](counting-the-two-evaluation-relations-and-an-abel-test-for-their-lengths.md#the-probability-of-eligibility) and the [rank computation](how-often-powered-relations-can-satisfy-a-polynomial-equation-at-the-original-prime.md#a-convergent-rank-series-and-its-missing-mass). We recall the inputs to the summation. Put $\lambda=(\ln2)/10^7$. The measured $`\widehat W_j`$ differs by $O(j^{-3})$ from a nonincreasing $`W_j`$ and $`\widehat W_j\gg L(j)`$. At a retained index, except for a conditional fraction at most $\exp(-c j^3)$, the selected factor is a strict record with

~~~math
    z=\frac{d}{j+1/2},\qquad
    W_j\le v=\frac H\lambda+z(1-H/\lambda)\le W_j+j^{-2},
                   \qquad 0\le z\le v\le0.51 .                      \tag{7}
~~~

The integrand is at most $3z$. The bounded integrands on the exceptional fractions make a negligible contribution even after division by $`\widehat W_j`$. At discarded indices the coefficient is zero.

For $d\le\sqrt A$, (7) bounds the part of the second sum in (3) by

~~~math
             O\left(\sum_{j\ge A}\frac{\sqrt A}{j^2 L(j)}\right)
                       = O\left(\frac{1}{\sqrt A L(A)}\right).
~~~

If $H>(\ln d)^{-2}$, then $`\widehat W_j\gg(\ln j)^{-2}`$ by (7). Thus the second sum from such vectors is

~~~math
          \ll B\sum_{j\ge A}\frac{(\ln\ln j)^3}{j(\ln j)^2}
                \ll B\frac{(\ln\ln A)^3}{\ln A}.
~~~

Both estimates also bound the corresponding parts of the first sum after multiplication by $`O(\widehat W_A)`$, since $`\widehat W_j\ll\widehat W_A`$ for $j\ge A$.

It remains to consider $d>\sqrt A$ and $H\le(\ln d)^{-2}$. In a shell ending at $X$ we have $H\le4/(\ln X)^2$, so (6) applies. For any one degree $d$ in this shell, take the first contributing index $J\ge A$. All contributions at that degree together, allowing polynomials and choices to change with the index, are bounded in the two sums by

~~~math
  \sum_{j\ge J}\frac{3d}{j^2}\ll\frac dJ\ll B\Lambda(X),\qquad
  \sum_{j\ge J}\frac{3d}{j^2\widehat W_j}
         \ll \frac{d}{J L(J)}\ll\frac{B}{\ln X}.                    \tag{8}
~~~

Here $J\ge d>\sqrt X$ and $d/J\le 2B\Lambda(J)$ by (2) and (7). The integral bounds with $L$ follow, for instance, by summing over intervals $[2^t J,2^{t+1}J)$. Multiplying by (6) gives at most

~~~math
              O\left(\frac{B\ln\ln X}{(\ln X)^3}\right),\qquad
              O\left(\frac{B}{(\ln\ln X)^2}\right)
~~~

respectively per shell. Since $\ln X$ doubles from shell to shell, the two sums are $O(B L(A)/(\ln\ln A)^2)$ and $O(B/\ln\ln A)$ respectively. This proves (3).

## An average over pairs without a prescribed list

Give every vector in each rank experiment its conditional probability times its integrand divided by $j$, keeping $j\ge A$ and (2). This defines a finite measure $\mu$ of total mass $`O(\widehat W_A)`$ by the rank formula. In each shell choose $u$ separately for each vector subject only to $X\le ud\le3X$ and $\ell\nmid u$, and write $F=P(T^u)$. Use strict records as before. Denote the measure on the resulting polynomials in this shell by $`\mu_X`$. Then

~~~math
   \boxed{\displaystyle
   \sum_X\iint\frac{\deg\gcd(F\bmod\ell,G\bmod\ell)}{X}\,
                    d\mu_X(F)\,d\mu_X(G)
        \ll\frac{B\widehat W_A^2}{(\ln\ln A)^2}.}                     \tag{9}
~~~

Each choice may depend on its vector but is made before the vectors are paired. If growth fails, division by the square of the full rank tail gives $O(B/(\ln\ln A)^2)$ for the mean overlap, counting a pair as zero if it misses the cutoffs or belongs to different shells.

Indeed the exceptional vectors and those with $H>(\ln d)^{-2}$ together have mass $`O(B\widehat W_A(\ln\ln A)^3/\ln A)`$ by the preceding proof. Since the integrand in (9) is at most three, it suffices to use the remaining measure. In one nonempty shell let $m$ be its mass and $a$ the largest mass at any one original degree, so $a\ll B\Lambda(X)$ by (8). For each degree of positive mass $`m_d`$, independently include that degree with probability $`m_d/a`$ and draw one polynomial according to its conditional law there. The count $M$ has mean $m/a$ and second moment at most $(m/a)^2+m/a$.

Apply (4) to this random collection with the same $R$ as in (6), taking the empty sum as zero. After multiplying the expectation by $a^2$, the ordered pairs of different degrees on the left use exactly the product measure in (9). Since $M\le X$ and $h\sigma(R)\le2$, their contribution in this shell is

~~~math
                 \ll \frac{am\ln X + m^2}{(\ln\ln X)^2}.
~~~

Equal degrees add at most $3am$, absorbed in the same estimate. Now $`a\ln X\ll B L(X)\ll B\widehat W_A`$ and the shell masses sum to $`O(\widehat W_A)`$. This gives (9).

## When the rank cutoff follows from exposed slopes

Suppose growth fails and the [upper limit in (1)](exposed-degree-records-and-the-tauberian-threshold.md#degree-records) is finite. Write $`(D_i,h_i)`$ for the successive exposed vertices of that note, using natural log measures. The formula for $`A_*`$ gives

~~~math
              \frac{h_i-h_{i+1}}{D_{i+1}-D_i}
                         \ll \frac{\Lambda(D_{i+1})}{D_{i+1}} .
~~~

For a large strict degree $d$, take $`D_i`$ the last exposed degree at most $d/2$. The lower convex hull lies below the record at $d$. All its slopes from $`D_i`$ to $d$ have absolute value $O(\Lambda(d)/d)$ because their right endpoints exceed $d/2$. Consequently $`0\le h_i-H\ll\Lambda(d)`$.

At a nonexceptional index in (7), testing the degree $`D_i`$ competitor in the cost minimum gives

~~~math
      (\lambda-H)\frac{d-D_i}{j+1/2}
             \le (h_i-H)\left(1-\frac{D_i}{j+1/2}\right)
                         +\lambda j^{-2}.
~~~

Since $H\le0.51\lambda$, this gives $d/j\ll\Lambda(d)+j^{-2}$. For $d\ge\sqrt j$ this is $O(\Lambda(j))$, and for smaller degrees the same conclusion is automatic. Thus (2) holds for some fixed $B$. Under these hypotheses the share of the full rank tail meeting (1) is $O((\ln\ln A)^{-2})$, uniformly in all the lists.
