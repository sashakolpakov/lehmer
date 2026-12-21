# The order threshold for binary coverage in boundedly many periods

Write $\gamma$ for Euler's constant. The sharp constant multiplying the bit length in the order requirement for coverage in a bounded number of full periods is

~~~math
                    c_*=2e^\gamma\ln 2=2.4690906\ldots .
~~~

The endpoint is included. Below it, products of consecutive primes starting at two give the worst exponent for the number of periods. This distinguishes binary **coverage** from the weaker requirement of exponential binary growth.

## The threshold and the exponent

At an odd prime $p$ let $n=\lceil\log_2 p\rceil$, $b=\ln p$ and $`R=\mathop{\mathrm{ord}}_p(x)`$ for $x\in\mathbb F_p^\times$. Write

~~~math
       S_m(x)=\left\{\sum_{i=0}^{m-1}\epsilon_i x^i:
                              \epsilon_i\in\{0,1\}\right\},\qquad
       q(p,x)=\min\{q\ge1:S_{qR}(x)=\mathbb F_p\}.
~~~

Each position can be used only once. In $q$ complete periods every site of one period can occur with any multiplicity between zero and $q$.

**Theorem.** There is an absolute $C$ such that whenever $R\ge n$,

~~~math
     \boxed{\displaystyle
       q(p,x)\le C\left(1+
         \frac{(\ln(2R))^{(e^\gamma b/R-1/2)_+}}{\sqrt{\ln\ln(2R)}}\right).}                    \tag{1}
~~~

In particular $q(p,x)$ is bounded by an absolute constant whenever $R\ge 2e^\gamma b$, which includes $`R\ge c_* n`$. For every fixed $`1\le c\lt c_*`$ there are infinitely many inputs with $cn\le R\lt cn+c$ and

~~~math
      \boxed{\displaystyle
         q(p,x)\gg_c
           \frac{(\ln R)^{e^\gamma(\ln2)/c-1/2}}{\sqrt{\ln\ln R}}.}    \tag{2}
~~~

Thus the order of magnitude in (1) is sharp for each such limiting ratio $R/n$. In particular no constant number of periods works uniformly at orders at least $n$.

The [binary coverage equivalence](binary-coverage-from-blocks-of-ordinary-powers.md#recovering-the-gap-from-ordinary-binary-coverage) now extends to the sharp order threshold. A positive uniform lower bound for the log measures of nontorsion algebraic units is equivalent to the existence of an integer $C_1$ such that **every** $x$ of order $`R\ge c_*n`$ at every odd prime satisfies $S_{C_1 n}(x)=\mathbb F_p$. Indeed the existing equivalence handles $R\ge 3n$, and (1) supplies $O(n)$ positions in the intervening range. Conversely the assertion includes the previous range. Any smaller constant in the order condition makes this coverage assertion false by (2), since a bounded multiple of $n$ positions then fits into a bounded number of periods on those examples.

## The determinant inequality at the endpoint

Consider the integer relation lattice $\Lambda$ on a full period of length $R$, of determinant $p$. For the estimates below take $R\ge2$. Set $\sigma=e^{-\gamma}$. We will prove

~~~math
       \boxed{\displaystyle
       \tau(\Lambda^\vee)\ge
         \exp\left(-C_0-\frac{(b-\sigma R/2)_+}{\varphi(R)}\right),}    \tag{3}
~~~

with an absolute $C_0$, where $\tau$ is the least normalized determinant of a positive-rank sublattice and $\varphi$ is Euler's totient. We use the [divisor graph for a cycle](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#a-determinant-on-the-divisor-graph). The extra term $C_0$ in the exponent lets us reach the limiting constant $\sigma/2$ while paying for the exceptional small primes.

For a subset $E$ of the divisors of $R$ excluding $R$ put

~~~math
       D=\sum_{\substack{v\mid R\\ v\notin E}}\varphi(v),
       \qquad h=R-D=\sum_{v\in E}\varphi(v).
~~~

Join $v$ and $v\ell^a$ whenever both divide $R$, $\ell$ is prime and $a\ge1$. Give this edge capacity $\varphi(v)\ln\ell$, and denote by $W(E)$ the sum of capacities of edges crossing from $E$ to its complement. We need the inequality

~~~math
                        W(E)\ge \sigma R-C_2D                            \tag{4}
~~~

for an absolute $C_2$ and every $R,E$.

### The small primes can absorb the entire deficit

For each finite set $A$ of primes put

~~~math
       R_A=\prod_{\ell\in A}\frac{\ell}{\ell-1},\qquad
       S_A=\sum_{\ell\in A}\frac{\ln\ell}{\ell-1}.
~~~

For the initial segment $A_y$ of all primes through $y$, [Mertens' first and third estimates](https://math.mit.edu/classes/18.785/2016fa/ProblemSet9.pdf#page=2) give

~~~math
                   S_{A_y}=\ln y+O(1),\qquad
                   R_{A_y}=e^\gamma\ln y+O(1).                        \tag{5}
~~~

The first formula uses the convergence of $\sum_{\ell}\ln\ell/(\ell(\ell-1))$. The bounded additive error in the second follows by exponentiating the logarithmic estimate with error $O(1/\ln y)$.

We claim that for absolute constants $B_0$ and $B_1$,

~~~math
          \sigma(R_A-1)\le S_A+B_1|A\cap A_{B_0}|                     \tag{6}
~~~

for every finite $A$. First maximize the deficit $\sigma(R_A-1)-S_A$ among subsets of $A_y$. If a maximizing set is nonempty with largest element $q$, deleting $q$ cannot improve the deficit, so

~~~math
                 \sigma R_A/q\ge \ln q/(q-1).
~~~

Thus $\sigma R_A>\ln q$. Adding any missing prime $\ell\lt q$ would strictly increase the deficit by $(\sigma R_A-\ln\ell)/(\ell-1)$. The maximizing set must be an initial segment or empty. By (5) this bounds the deficit by an absolute $B_1\ge0$ for all finite sets.

Second, choose $B_0\ge2$ so large that $\sigma R_{A_y}/2\le\ln y$ for all $y>B_0$. If $A$ avoids $A_{B_0}$, insert its primes in increasing order. At the insertion of $\ell$ the product for the preceding set $A'$ is at most $R_{A_\ell}/2$ since it omits the prime two. The change in deficit is $(\sigma R_{A'}-\ln\ell)/(\ell-1)\le0$. This proves (6).

### Routing on the divisor graph

Write $\mathcal P$ for the primes dividing $R$. For a total ordering of $\mathcal P$ define

~~~math
           v_\ell=\frac1{\ell-1}
                    \prod_{q\ {\rm before}\ \ell}\frac q{q-1}.
~~~

There is a probability distribution on the orderings such that simultaneously for all $\ell\in\mathcal P$,

~~~math
              \sigma\mathbb E v_\ell
                   \le \frac{\ln\ell}{\ell-1}
                              +B_1\mathbf 1_{\ell\le B_0}.             \tag{7}
~~~

Here is the [convex separation argument](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#sending-the-weights-to-the-top-divisor). If the vector on the right lay outside the convex hull of the vectors $\sigma v$ plus the nonnegative orthant, a nonnegative linear functional would be strictly smaller there than on that hull. Order the primes by decreasing coefficient of this functional. On every initial segment $A$ of this ordering the sum of the entries of $\sigma v$ telescopes to $\sigma(R_A-1)$. By (6) this is at most the sum on that segment of the entries on the right. Since the functional is a nonnegative combination of initial segment sums, strict separation is impossible.

Send mass $\sigma\varphi(v)$ from every vertex $v$ up to $R$ by raising each prime exponent directly to its maximum in the chosen order. Skip a prime already at its maximum. The load on an edge out of $v$ raising the exponent of $\ell$ is at most

~~~math
                  \sigma\varphi(v)
                  \prod_{q\ {\rm before}\ \ell}\frac q{q-1}.
~~~

Indeed each earlier exponent at $v$ must already be maximal. Summing over its original possibilities contributes the ratio $\sum_{i=0}^a\varphi(q^i)/\varphi(q^a)=q/(q-1)$ if $q^a$ is the full power in $R$. By (7) the average edge load is at most the capacity plus $B_1(\ell-1)\varphi(v)$ for $\ell\le B_0$, with no excess allowed elsewhere.

The sum of these extra allowances over crossing edges actually used is $O(D)$. Charge each to its endpoint outside $E$. For each fixed small prime $\ell$, that vertex $w$ has at most one outgoing jump. If it is at the maximal exponent, the sum of the totients of all lower vertices jumping to it along this prime is $\varphi(w)/(\ell-1)$. Hence the entire charge is $O(\varphi(w))$ since the exceptional prime list is fixed. All mass from $E$ must cross the cut, so $\sigma(R-D)\le W(E)+O(D)$. This proves (4).

### From the cut to every dual sublattice

Set $\lambda=C_0+(b-\sigma R/2)_+/\varphi(R)$ with $C_0\ge C_2/2$. If (3) fails, then

~~~math
        \min_{N\subseteq\Lambda}
             \big(\ln\det N+(R-\mathop{\mathrm{rank}}N)\lambda\big)
                    \lt b .                                           \tag{8}
~~~

Indeed a primitive dual sublattice of rank $j$ and determinant less than $e^{-j\lambda}$ has annihilator in $\Lambda$ of determinant less than $p e^{-j\lambda}$ by complementary covolumes. Saturating a dual sublattice can only decrease its determinant.

Choose a minimizer of greatest rank. As in the [full-period argument](binary-coverage-from-blocks-of-ordinary-powers.md#a-full-period), the span of this minimizer is invariant under the cyclic shift. In fact the greatest-rank minimizing span is unique by the sum and intersection determinant inequality, and both cost and lattice are preserved by the shift. Its rational span is an ideal of $\mathbb Q[X]/(X^R-1)$. Thus for a subset $E$ of the divisors the saturation in $\mathbb Z^R$ has basis the $h$ fitting shifts of

~~~math
       F=\prod_{\substack{v\mid R\\v\notin E}}\Phi_v,\qquad
       D=\deg F,\qquad h=R-D .
~~~

Here $\Phi_v$ is the cyclotomic polynomial and the basis assertion follows by monic division. The saturation index over the minimizer is one. Indeed the minimizer is saturated in $\Lambda$ by optimality, so the index divides $p$, and an index of $p$ would violate (8) since an integral lattice has covolume at least one. Consequently $F(x)=0$ if $h>0$. The order is $R$ and $p\nmid R$, so the only factor of $X^R-1$ among these cyclotomic polynomials vanishing at $x$ is $\Phi_R$. Thus $R\notin E$, also true for $h=0$, and $D\ge\varphi(R)$.

By the [complementary resultant formula (3) and the edge bound following it](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#a-determinant-on-the-divisor-graph),

~~~math
     2\ln\det N
        =\ln|\mathop{\mathrm{Res}}(F,(X^R-1)/F)|\ge W(E).
~~~

For rank zero we use determinant one. By (4) the cost in (8) is therefore at least

~~~math
        \sigma R/2+D(\lambda-C_2/2)
             \ge \sigma R/2+(b-\sigma R/2)_+\ge b ,
~~~

a contradiction. This proves (3).

## Counting periods from above

The direct cube covering bound from (3) would give $q(p,x)\ll e^u$ with $u=(b-\sigma R/2)_+/\varphi(R)$. We gain a square root by separating the successive invariant subspaces. Put

~~~math
       \delta=(b-\sigma R/2)_+,\qquad
       u=\delta/\varphi(R),\qquad J=\max(1,\lceil u\rceil).
~~~

We claim for every order $R\ge2$ that

~~~math
         \boxed{\displaystyle
          q(p,x)\ll 1+e^u\sqrt{\frac{\varphi(R)}{R}} .}                \tag{9}
~~~

For each $1\le j\le J$ take the greatest-rank minimizer $N_j$ of the cost in (8) at $\lambda_j=C_0+j$. Write $`U_j=\mathop{\mathrm{span}}N_j`$ and $`D_j=\mathop{\mathrm{codim}}U_j`$, and start with $N_0=U_0=0$, $D_0=R$. The [minimizer comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives nested $U_j$, with $N_j=\Lambda\cap U_j$. Each is invariant under cyclic shift. If $D_j>0$, its cost is strictly below $b$ by the greatest-rank rule. The cut bound from the preceding section then gives

~~~math
             b>\sigma R/2+j D_j,\qquad D_j\ge\varphi(R).
~~~

In particular $D_j\le\delta/j$ for $j\ge1$, and $U_J=\mathbb R^R$.

### The cost of one step

Consider a step with $U_{j-1}\ne U_j$. Write $W=U_{j-1}^\perp$, $P$ for orthogonal projection onto $W$, $V=U_j\cap W$ and $\Gamma=P N_j$. This is a full lattice in $V$ since $N_{j-1}$ is primitive in $N_j$. Comparison with kernels of orthogonal quotients in the minimizing cost gives $\tau(N_j^\vee)\ge e^{-\lambda_j}$. Since $\Gamma^\vee=N_j^\vee\cap V$ in $U_j$, also $\tau(\Gamma^\vee)\ge e^{-\lambda_j}$.

Write $\mathcal B=[-1,1]^R$. Cyclic invariance makes all squared lengths $`\|Pe_i\|^2`$ equal to $\rho=D_{j-1}/R$ by the trace. Thus with $w_i=Pe_i/\sqrt\rho$ one has

~~~math
      \|w_i\|=1,\qquad \sum_i\rho w_i w_i^{\mathsf T}=I_W,\qquad
           \sum_i[-\rho w_i,\rho w_i]=\sqrt\rho\,P\mathcal B .
~~~

Apply the [central section covering estimate for this form of zonotope](bounding-every-finite-moment-of-the-series-of-finite-maxima.md#covering-every-central-section-at-a-constant-scale) in $W$, with section $V$ and lattice $\Gamma$. It uses only the displayed identity decomposition and the dual determinant bound, via [Letwin, Reis and Rothvoss, Lemma 4.3](https://hexagonmath.org/pdf/2612.01564v1#page=13). It gives

~~~math
               V=\Gamma+6e^{\lambda_j}\sqrt\rho\,
                                      (P\mathcal B\cap V).
~~~

Every point of $P\mathcal B\cap V$ has a lift in $\mathcal B\cap U_j$, since the kernel of $P$ is $U_{j-1}\subset U_j$. Hence for any point of $U_j$, subtracting a point of $N_j$ and a vector of sup norm at most $6 e^{\lambda_j}\sqrt{D_{j-1}/R}$ leaves a point of $U_{j-1}$. An unchanged span needs no correction.

### Summing the steps

Work down from $U_J$ to $U_0$. The resulting sup covering radius of $\Lambda$ is at most

~~~math
     6 e^{C_0}\sum_{j=1}^J e^j\sqrt{D_{j-1}/R}
         \ll 1+\sqrt{\delta/R}\sum_{j=2}^J\frac{e^j}{\sqrt{j-1}}
         \ll 1+e^u\sqrt{\varphi(R)/R}.
~~~

Indeed for $J\ge2$ the successive terms of the second sum increase by factors at least $e/\sqrt2$, and $u\le J\lt u+1$. For $J=1$ the sum is empty. Given a residue, take an integer representative, subtract the vector with all entries $q/2$ and apply covering. For $q$ at least twice the radius, subtract the resulting lattice point from the original representative. Its new digits lie between zero and $q$, proving (9).

For $R\ge n$ we have $b/R\le\ln2$. We also have

~~~math
                 1\le\frac R{\varphi(R)}
                      \le e^\gamma\ln\ln(2R)+C_3 .                    \tag{10}
~~~

Indeed replacing the distinct prime factors by the same number of consecutive primes starting at two only increases the product in (5), and the resulting primorial is at most $R$. Its largest prime is $O(\ln(2R))$ by the [prime number theorem for the sum of log primes](https://alexkontorovich.github.io/PrimeNumberTheoremAnd/blueprint/corollaries-chapter.html). Apply (5) and enlarge the absolute constant $C_3$ if needed.

Set $a=(b/R-\sigma/2)_+$. The function $z\mapsto e^{az}/\sqrt z$ is log-convex, so its maximum on the interval (10) is attained at an endpoint. At the lower endpoint it is bounded absolutely since $a\le\ln2$. Using the upper endpoint gives (1) by (9).

## A lower bound from primorial periods

Take $R=\prod_{\ell\le y}\ell$ over primes and write $D=\varphi(R)$. Let $N$ be the integer lattice of all relations at a primitive complex $`R`$th root, in $R$ coordinates. The [discriminant calculation for squarefree cycles](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#matching-sublattices) gives

~~~math
              \ln\det N=\tfrac12 D S_{A_y}.
~~~

The projection $P$ perpendicular to the span of $N$ sends $\mathbb Z^R$ to a lattice of covolume $1/\det N$ in dimension $D$, since $N$ is primitive. Every relation in $N$ vanishes also at $x$ by divisibility by $\Phi_R$, so distinct residues require distinct projected words. We obtain

~~~math
       |S_{qR}(x)|\le (\det N)(q+1)^D\binom RD^{1/2}.                  \tag{11}
~~~

Indeed $P[-1/2,1/2]^R$ covers the projected space modulo the projected lattice by rounding before projection. It therefore contains a measurable fundamental region, obtained for example by selecting the lexicographically first representative in each finite intersection with a lattice coset. Add this region at each distinct projected word using digits from zero to $q$. The translates are disjoint and their union lies in $P[-1/2,q+1/2]^R$. The volume of the projected unit cube is the sum of the absolute maximal minors of an orthonormal row matrix for the projection, by the zonotope volume formula. This formula follows by adjoining one segment at a time, since the volume increment is its length times the volume of the projection perpendicular to the segment. The sum is at most $\binom RD^{1/2}$ by Cauchy–Schwarz and Cauchy–Binet. This proves (11).

For $q=q(p,x)$ and $R\ge n$, taking logarithms in (11) gives

~~~math
 \begin{aligned}
       \ln(q+1)
        &\ge \frac bD-\tfrac12 S_{A_y}
                     -\tfrac12\ln(\mathrm e R/D)
        \\ &\ge \left(e^\gamma\frac bR-\frac12\right)\ln\ln R
                     -\tfrac12\ln\ln\ln R-O(1).
 \end{aligned}                                                        \tag{12}
~~~

Here $R/D=R_{A_y}$, $\ln R\sim y$ by the prime number theorem, and (5) applies.

Finally fix $`1\le c\lt c_*`$ and take $n=\lfloor R/c\rfloor$. For every sufficiently large primorial $R$ there is a prime of bit length $n$ with $p\equiv1\bmod R$. In fact apply the [Siegel–Walfisz theorem](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11) in the interval $(2^{n-1},2^n)$, with modulus $R=O(n)$, so the main term dominates the error. Choose any $x$ of order $R$ in the cyclic group $\mathbb F_p^\times$. Then $b/R=(\ln2)/c+O(1/R)$, and (12) yields (2).

For these same inputs, (11) shows that at any fixed number of periods the log size of the support is at most $(e^{-\gamma}/2+o(1))R$. Thus below the threshold the covered fraction can even tend to zero exponentially in the order.
