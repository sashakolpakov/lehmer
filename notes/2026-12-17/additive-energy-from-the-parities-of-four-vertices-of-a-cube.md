# Additive energy from the parities of four vertices of a cube

Let $`A\subset\mathbb Z^d`$ be finite and nonempty, put $`N=|A|`$, and let $`M`$ be the largest number of its elements in any one class modulo $`2\mathbb Z^d`$. Write $`\mathcal E(A)`$ for the number of ordered quadruples in $`A^4`$ satisfying $`a+b=c+e`$. Then

~~~math
 \rho:=\frac{\mathcal E(A)}{N^3}\le\left(\frac MN\right)^{1/4}.       \tag{1}
~~~

More precisely, $`\rho^4`$ is at most the probability that four independent uniform elements of $`A`$ sum to zero modulo two. The proof uses the ordinary ordered cubes in $`A`$, including degenerate ones.

## The two counts of cubes

For a displacement $`h`$ let $`r(h)`$ count the $`a`$ with $`a,a+h\in A`$. For a pair $`h,k`$ let $`r(h,k)`$ count the $`a`$ with $`a,a+h,a+k,a+h+k\in A`$. One has

~~~math
 \sum_h r(h)=N^2,\qquad \sum_k r(h,k)=r(h)^2,\qquad
 \sum_{h,k}r(h,k)=\mathcal E(A).
~~~

The two distributions of the displacements in a uniform ordered square have the same marginal $`p(h)=r(h)^2/\mathcal E(A)`$. Write $`P(h,k)=r(h,k)/\mathcal E(A)`$ for their joint law. Its Shannon entropy satisfies $`H(P)\le 2H(p)`$. Jensen's inequality gives $`H(p)\le2\ln\sum_h\sqrt{p(h)}=\ln(N/\rho)`$ and $`\sum_{h,k}P(h,k)^2\ge\exp(-H(P))`$. Hence the number $`C_3(A)`$ of ordered cubes satisfies

~~~math
 C_3(A)=\sum_{h,k}r(h,k)^2\ge N^4\rho^4.                              \tag{2}
~~~

Indeed a pair of parallel squares determines their bases and the third displacement. In the other direction take the four even vertices of any cube with base $`a`$ and displacements $`h,k,l`$. In their fixed order they are

~~~math
                  a,\quad a+h+k,\quad a+h+l,\quad a+k+l.
~~~

Their sum is $`4a+2(h+k+l)`$. They determine the cube uniquely since, for example, $`2h=(a+h+k)+(a+h+l)-(a+k+l)-a`$, and doubling is injective. Thus $`C_3(A)`$ is at most the number of ordered quadruples in $`A^4`$ whose sum has zero parity. Three entries fix the parity of the fourth, giving $`C_3(A)\le MN^3`$. Combining with (2) proves both assertions.

## Restricted pair sums in a prime field

Fix $`0<\eta<1`$. Use the constants, exceptional primes and marked unit from the [two-block parity and sieve theorem](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md). Explicitly, outside $`O_\eta(X^\eta)`$ exceptional primes up to $`X`$, take any sufficiently large prime $`p`$, put $`n=\lceil\log_2p\rceil`$, and take $`x\in\mathbb F_p^\times`$ of order at least $`n`$ with $`g=n^{-1}\ln |S_n(x)|\le s(\eta)`$. Here $`S_m(x)`$ consists of the distinct sums of subsets of the first $`m`$ powers starting at one. There is a marked unit of degree $`d`$ such that, for each $`0<\gamma<1`$, the following holds at all but at most $`ng/(\gamma\ln2)`$ integer widths $`\lceil n/2\rceil\le m\le n`$.

Put $`Y=|S_m(x)|`$ and $`L=2^{(1-\gamma)d}`$. For each nonempty $`E\subseteq S_m(x)`$ put $`\delta_E=|E|/Y`$ and $`D_E=\max(1,\delta_E L)`$. Then

~~~math
 \frac{\mathcal E(E)}{|E|^3}
 =\frac{1}{p|E|^3}\sum_{j=0}^{p-1}
       \left|\sum_{e\in E}\exp(2\pi i j[e]/p)\right|^4
 \le D_E^{-1/4}.                                                       \tag{3}
~~~

Here $`[e]`$ is any integer representative. Indeed the marked native support lies in the rank-$`d`$ lattice $`\mathbb Z[\alpha]`$ and has at most $`Y/L`$ endpoints in each parity class at these widths. Its two-fold sumset reduces injectively by the sieve. The same injection preserves every quadruple relation for every subset. Apply (1) to its unique native lift and use character orthogonality.

Take any two nonempty subsets $`E,F\subseteq S_m(x)`$, any $`u\in\mathbb F_p^\times`$, and any set of pairs $`\Gamma\subseteq E\times F`$ of size $`\sigma|E||F|`$. Then

~~~math
 \left|\{e+uf:(e,f)\in\Gamma\}\right|
 \ge \sigma^2\sqrt{|E||F|}\,(D_E D_F)^{1/8}.                        \tag{4}
~~~

The squared representation counts on the restricted pairs sum to at most the mixed energy of $`E,uF`$. Cauchy–Schwarz applied to their difference multiplicities bounds that energy by $`\sqrt{\mathcal E(E)\mathcal E(F)}`$, since scaling preserves self-energy. A second application of Cauchy–Schwarz and (3) give (4). For the full support on both sides the bound becomes $`\sigma^2 Y2^{(1-\gamma)d/4}`$, simultaneously for every scalar, including the adjacent-block value $`u=x^m`$.

## Limits on the exponent

Any dimension-independent estimate $`\rho\le C(M/N)^c`$ for all finite lattice sets has $`c\le\log_2(3\sqrt3/4)=0.3774\ldots`$. For each $`d`$ take all lattice points in a Euclidean ball of radius $`R_d`$. At fixed $`d`$ each parity class has asymptotic fraction $`2^{-d}`$ as the radius tends to infinity, by Riemann sums on each coset of $`2\mathbb Z^d`$. Take $`R_d\ge d^2`$ sufficiently large to give $`M/N\le(1+1/d)2^{-d}`$. The $`d`$th root of the normalized energy of these balls tends to $`4/(3\sqrt3)`$. Taking $`d`$th roots forces the claimed inequality for $`c`$. [Long, lattice-ball energy asymptotic](https://arxiv.org/abs/2608.16444)

The exponent four in the lower cube count (2) already has the correct order for general sets. For fixed $`0<t<1`$ retain each integer of $`[1,B]`$ independently with probability $`t`$. As $`B\to\infty`$ the normalized square and cube counts of the retained set tend in probability to $`c_2t`$ and $`c_3t^4`$, respectively, for positive absolute $`c_2,c_3`$. To see this, the ordered $`k`$-cubes in the full interval for $`k=2,3`$ number $`(c_k+o(1))B^{k+1}`$ by Riemann sums in the base and displacements. The parameter region has positive volume; a coincidence of any two vertices lies on a hyperplane and costs one dimension. Each remaining cube survives with probability $`t^{2^k}`$. Pairs of cubes sharing a vertex likewise cost one dimension, so the variance of the unnormalized count is $`O_k(B^{2k+1})`$. Finally the retained size divided by $`B`$ tends to $`t`$. Sending $`t\downarrow0`$ precludes an estimate $`C_3(A)/N^4\gg\rho^b`$ with $`b<4`$. This leaves a gap between $`1/4`$ and $`\log_2(3\sqrt3/4)`$ in (1), where the parity information can matter beyond its use in the upper cube count.
