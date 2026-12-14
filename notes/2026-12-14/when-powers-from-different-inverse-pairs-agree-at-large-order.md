# When powers from different inverse pairs agree at large order

Let $B$ be the monic reciprocal minimal polynomial of a nontorsion unit after grouping conjugates whose quotient is a root of unity and multiplying each group. Its roots are $z_1^{\pm1},\ldots,z_s^{\pm1}$ with distinct inverse pairs, and no two distinct roots have torsion quotient. Assume $s\ge2$. Write $H=\ln M(B)$. For a marked binary collision at a prime, this normalization preserves the logarithmic Mahler measure of the original marked factor. Its all-width extraction bound therefore applies to the original prime positions. [Normalization and transfer](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md#the-degree-relevant-to-a-signed-relation)

Set $t_i=z_i+z_i^{-1}$ and $Q(X)=\prod_i(X-t_i)$. The integral polynomials $D_0=2$, $D_1=X$, $D_{j+1}=XD_j-D_{j-1}$ satisfy $D_k(z+z^{-1})=z^k+z^{-k}$. For any positive $k,l$ and rational prime $p$, let $c_p(k,l)$ count the **ordered pairs of different residue traces** $u,v$ among the distinct geometric roots of $\bar Q$ satisfying
```math
                            D_k(u)=D_l(v).
```
This tests equality up to inversion of two powers from different pairs. The two roots can both have large multiplicative order. At every choice of strides,
```math
 H\ \ge\ \frac{\sum_p c_p(k,l)\ln p-s(s-1)\ln4}{(s-1)(k+l)}.       \tag{1}
```
Any subset of primes gives a lower bound too. For example, when the original marked factor is Salem, a right side greater than or equal to $(\ln2)/m$ gives at least one in $m$ original positions at every width. The exterior conjugate then has $`m`$th power at least two, so the largest term dominates any finite signed sum at the positions spaced by $m$. For any original signature a lower bound $H\ge h>0$ retains a fraction at least $0.67/\lceil\ln(23)/(2h)\rceil$. [All-width extraction](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## An integer that measures all the equalities

Define
```math
      W_{k,l}=\prod_{i\ne j}\bigl(D_k(t_i)-D_l(t_j)\bigr).
```
This is a nonzero rational integer. It is a Galois-invariant product of algebraic integers. Equality at two different labels would imply $z_i^k=z_j^{\pm l}$, and equality of their positive absolute heights forces $k=l$. That would give a torsion quotient of two distinct roots of $B$. In particular the argument applies even when $k=l$.

To see that $v_p(W_{k,l})\ge c_p(k,l)$ at every prime, work at one place of a splitting field. For each counted pair of distinct residue traces, multiply the factors over all lifts of its two entries. This subproduct is integral, has positive valuation, and is fixed by inertia because inertia preserves each residue fiber. Its valuation in the normalization $v_p(p)=1$ is therefore a positive integer. Distinct ordered pairs use disjoint factors. This proof also covers primes ramified in the splitting field.

For $h_i=|\ln|z_i||$ one has $\sum_i h_i=H$ and $|D_k(t_i)|\le 2\exp(kh_i)$. Each logarithm in the product is at most $\ln4+kh_i+lh_j$. Summing gives (1). The count is computable over the residue field, for example by factoring $Q$ and comparing the two power maps on its roots over a splitting extension. In characteristic zero $W_{k,l}$ is the norm of the same difference on the algebra of ordered pairs of distinct roots. At $l=1$ it is also $\prod_i Q(D_k(t_i))/(D_k(t_i)-t_i)$, interpreted as $\prod_i Q'(t_i)$ for $k=1$.

## One polynomial gcd for several strides

Choose any finite nonempty set $K$ of distinct positive integers, let $m=|K|$, $N=ms$, and put $S=\sum_{k\in K}k$. Use the monic polynomial
```math
              A(X)=\prod_{k\in K}\prod_{i=1}^{s}(X-D_k(t_i)).
```
The factors indexed by each stride form a Galois-invariant set, so $A$ is integral. All $N$ roots are distinct by the height and nontorsion argument above, also for different powers of the same inverse pair.

At each prime $p$, label every distinct residue trace $u$ of $Q$ once for each $k\in K$. Write $C_p$ for the number of unordered pairs of different labels $(k,u),(l,v)$ having $D_k(u)=D_l(v)$. This includes all coincidences across strides, even $u=v$ if $k\ne l$. Then
```math
  H\ge\frac{m\ln|\mathop{\mathrm{disc}}Q|+
         2\sum_p C_p\ln p-N\ln(4N-3)}
        {2(N-1)S}.                                                   \tag{3}
```
For example, at any $p>N$ where $Q$ has squarefree reduction, the two inequalities
```math
            \deg\gcd(\bar A,\bar A')\ge N/2,\qquad
                         p\ge (4N-3)2^S                              \tag{4}
```
certify that a Salem mark retains **at least half the original positions**. This single sufficient test allows the collisions to be distributed arbitrarily among the strides. Indeed the derivative counts $N$ minus the number of distinct values. A value of multiplicity $r$ contributes $r-1$ to that difference and $\binom r2\ge r-1$ to $C_p$. More generally, if $L$ distinct values occur, Cauchy–Schwarz gives $2C_p\ge N(N/L-1)$. Substitution of (4) into (3) gives $H\ge N\ln2/(2(N-1))$. It remains open whether a uniform positive fraction can be certified for all inputs in the surviving gcd pattern.

For the lower bound on the discriminant, factor it into the discriminants within each stride and the squared resultants between strides. In each stride the Vandermonde product divided by the original trace Vandermonde is the symmetric algebraic integer
```math
        \prod_{i\lt j}\frac{D_k(t_i)-D_k(t_j)}{t_i-t_j}.
```
It is a nonzero rational integer since each divided difference is a polynomial with integral coefficients. For a collision of different residue traces within this stride, the denominators in the two specified fibers are units. The product of all divided differences joining those fibers has positive integral valuation by inertia invariance. For a collision across different strides the corresponding group of resultant factors has the same property, including when the two fibers coincide. Each factor belongs to at most one counted pair in its product. Thus $`|\mathop{\mathrm{disc}}Q|^m\prod_p p^{2C_p}`$ divides $`|\mathop{\mathrm{disc}}A|`$.

For the upper bound, evaluate the monic polynomial basis $1,D_1,\ldots,D_{N-1}$ at all the roots of $A$. Its determinant is a Vandermonde determinant. At the row indexed by $(k,i)$ the entries after the first are bounded by $2\exp((N-1)k h_i)$, since $D_j(D_k(t_i))=D_{jk}(t_i)$. The squared row norm is at most $(4N-3)\exp(2(N-1)k h_i)$. Hadamard's inequality gives $`\ln|\mathop{\mathrm{disc}}A|\le N\ln(4N-3)+2(N-1)SH`$ and proves (3). In particular the subtracted term grows as $N\ln N$ even though the calculation counts pairs among $N$ labels.

## A prime where all four roots have large order

Use the signed Salem polynomial $B=X^4-X^3-X^2-X+1$. Its trace polynomial is $Q(Y)=Y^2-Y-3$. The larger trace is greater than two and the smaller lies in $(-2,2)$. Irreducibility can be checked over the integers. Take
```math
  p=2886730683856840919258317,\qquad x=352772668373435721698886.
```
At this prime all four roots lie in the prime field and have the same order $320747853761871213250924$. Yet $x^{115}$ is another root, different from both $x$ and $x^{-1}$. Thus $c_p(115,1)\ge1$. Formula (1) gives
```math
        H\ge \frac{\ln(p/16)}{116}>\frac{\ln2}{2}.
```
The single prime calculation certifies **at least half of the positions** at every width marked by this quartic. The input itself has $\lceil\log_2 p\rceil=82$ and width six. Its four root orders exceed $(\ln p)^3$, so the earlier three-roots-in-a-small-subgroup test does not apply. That test's sufficient cutoff gives $H\ge1$; the exterior root of any signed Salem mark is below two. Using different powers and a lower threshold in (1) gives a nonvacuous test in the Salem class. [Earlier subgroup test](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md#a-one-third-bound-within-the-remaining-pattern)

The same half-density conclusion follows using only four primes at most 337 with the pooled estimate (3). Take $`K=\{1,9\}`$. Modulo $Q$, the ninth power trace is $D_9(t)=37t+48$, so the polynomial on the four labeled traces is
```math
               A(X)=(X^2-X-3)(X^2-133X-27).
```
All four primes below are coprime to $`\mathop{\mathrm{disc}}Q=13`$. Factoring $A$ gives
```math
     (p,C_p)=(2,2),(3,2),(37,1),(337,1).
```
For instance modulo two the polynomial is the square of an irreducible quadratic, giving one collision at each of its two geometric roots. The four contributions give $T=2^2 3^2\cdot37\cdot337=448884$. Now $m=2$, $N=4$ and $S=10$, so (3) gives $H\ge\ln(T/13)/30$. The exact comparison for one-half density is $448884>13\cdot2^{15}=425984$. Dropping any of the four primes falls below this threshold using the remaining displayed contributions.

Either certificate gives half the positions at **unbounded original widths**. Infinitely many primes $r$ admit a root $b$ of this quartic. Indeed if there were only finitely many, take a sufficiently large multiple $A$ of their product. Then $B(A)>1$ is congruent to one at every listed prime. If $m$ is the order of $b$, the nonzero integer $`\mathop{\mathrm{Res}}(B,X^m-1)`$ is divisible by $r$ and has absolute value at most $16e^{mH}$. Thus $m\ge(\ln r-\ln16)/H$. The Salem root lies below two, so $H<\ln2$ and all these roots are eligible for sufficiently large $r$. At width $a=\lfloor\log_2\lceil\log_2r\rceil\rfloor$ the signed quartic itself gives a collision for $a\ge5$. Every signed word $F$ at that width vanishing at $b$ has resultant with $B$ divisible by $r$ and of absolute value at most $a^4 e^{(a-1)H}<r$ for large $r$. It therefore vanishes at the Salem root as well. Consequently the even positions have distinct sums modulo each of these primes, with the same one-half constant independent of $r$.

The following PARI/GP calculation checks the certificate in the trace field and at the input prime. The last comparison uses only integers.

```gp
P=x^4-x^3-x^2-x+1; q=y^2-y-3;
if(!polisirreducible(P),error("quartic"));
z=Mod(y,q); a=2; b=z;
for(k=2,115,c=z*b-a; a=b; b=c);
if(norm(b-(1-z))!=-3501604319518348035060338521,error("mixed norm"));
p=2886730683856840919258317; w=Mod(352772668373435721698886,p);
if(!isprime(p)||logint(p,2)+1!=82,error("input"));
rs=polrootsmod(P,p); o=320747853761871213250924;
if(#rs!=4||vecmin(apply(z->znorder(z),rs))!=o||vecmax(apply(z->znorder(z),rs))!=o,error("orders"));
if(subst(P,x,w)!=0||subst(P,x,w^115)!=0||w^115==w||w^115==1/w,error("mixed power"));
if(p<=16*2^58,error("margin"));
a9=2; b9=z; for(k=2,9,c=z*b9-a9; a9=b9; b9=c);
if(b9!=37*z+48||charpoly(b9,x)!=x^2-133*x-27,error("ninth trace"));
A=(x^2-x-3)*(x^2-133*x-27); ps=[2,3,37,337]; counts=[2,2,1,1];
for(i=1,4,F=factormod(A,ps[i]); if(sum(j=1,matsize(F)[1],poldegree(F[j,1])*binomial(F[j,2],2))!=counts[i],error("trace collisions")));
if(prod(i=1,4,ps[i]^counts[i])<=13*2^15,error("pooled margin"));
```

## How much logarithmic mass can come entirely from large orders?

There is also an exact answer in the stride limit. Fix $B$. Every prime divisor of $W_{k,1}$ outside the discriminant of $Q$ witnesses a genuine equality between different residue traces. For a prime $p$ let $o_p$ be the least multiplicative order of **any** root of $B$ in the residue algebraic closure. For some constant $c_B>0$,
```math
 H=\limsup_{k\to\infty}\frac{1}{(s-1)k}
      \sum_{\substack{p\nmid\mathop{\mathrm{disc}}Q
                       \\ o_p>c_B\sqrt{\ln k}}}
                       v_p(W_{k,1})\ln p.                            \tag{2}
```
The integer valuation is used in (2). Replacing it by the number of distinct residue pairs is justified as a lower bound by (1). Equation (2) gives no uniform positive lower rate as $B$ varies.

Here are the details behind the growing order cutoff. For an integer $T\ge2$ take the finite set of primes dividing
```math
          |\mathop{\mathrm{disc}}Q|\prod_{m=1}^T
                       |\mathop{\mathrm{Res}}(B,X^m-1)|.
```
It contains every prime with $o_p\le T$. The sum of the logs of the distinct primes in it is $O_B(T^2)$ because each resultant has log absolute value at most $2s\ln2+mH$. For each prime in the set put $e_p=1+v_p(W_{1,1})$. Here $`|W_{1,1}|=|\mathop{\mathrm{disc}}Q|`$, so $e_p=1$ outside a fixed set. In the finite algebra $(\mathbb Z/p^{e_p}\mathbb Z)[X]/(B)$ the class of $X$ is a unit. Its order is at most the size $p^{2s e_p}$ of the algebra. Take $M$ to be $T$ times the product of these orders. Then $M\ge T$ and $\ln M=O_B(T^2)$. At every $k\equiv1\bmod M$ all native roots satisfy $z_i^k\equiv z_i\bmod p^{e_p}$ in the ring of integers of a splitting field. Consequently $W_{k,1}\equiv W_{1,1}\bmod p^{e_p}$ and $v_p(W_{k,1})=v_p(W_{1,1})$ at every prime of the finite set.

It remains to ensure that $W_{k,1}$ is large on this progression. For each compact pair $|z_i|=1$, require $z_i^{k-1}$ to be within a fixed $\delta_B>0$ of one. Taking $k=1+jM$ can meet all these requirements with $1\le j\le C_B$ by the pigeonhole principle on the compact torus, uniformly in $M$. Choose $\delta_B$ so that all factors from such an $i$ remain at least half the minimum separation of distinct $t_i$. For the other inverse pairs, $\ln|D_k(t_i)-t_j|=k h_i+o_B(1)$ as $k\to\infty$. Summation yields
```math
            \ln|W_{k,1}|=(s-1)kH+O_B(1)
```
on the selected sequence. All but at most $`\ln|\mathop{\mathrm{disc}}Q|`$ of this log mass occurs outside the finite set. Since $\ln k=O_B(T^2)$ and $k\to\infty$, a sufficiently small $c_B$ yields the lower side of (2). The upper side is the archimedean bound in the proof of (1). Thus it would suffice to obtain a field-independent positive lower slope from the high-order contributions; the calculation above evaluates that slope for one field at a time.

## A single finite test whose supremum is the logarithmic measure

There is an exact formulation using only congruence counts with one moving exponent. At $`p\nmid\mathop{\mathrm{disc}}Q`$ the roots of $Q$ lift uniquely from its geometric residue roots to an unramified extension of $\mathbb Q_p$. For $b\ge1$, count the ordered pairs of distinct such labels $u,v$ whose lifts satisfy $D_k(\tilde u)\equiv\tilde v\pmod {p^b}$. Denote this count by $c_{p,b}(k)$. These are finite ring calculations: lift the simple roots in the splitting residue field by Hensel's lemma through precision $b$. The count is independent of the chosen place. For a finite set $E$ of pairs $(p,b)$ with $`p\nmid\mathop{\mathrm{disc}}Q`$, define
```math
  L_B(k,E)=\frac{\sum_{(p,b)\in E}c_{p,b}(k)\ln p-s(s-1)\ln4}
                 {(s-1)(k+1)} .
```
Then for **every normalized reciprocal factor with $s\ge2$**,
```math
                     \sup_{k\ge1,\ E\text{ finite}} L_B(k,E)=H.       \tag{5}
```
Indeed each nonzero factor of $W_{k,1}$ has nonnegative integral valuation in this unramified extension. Its valuation counts exactly the precisions at which the corresponding congruence holds. Hence $v_p(W_{k,1})=\sum_{b\ge1}c_{p,b}(k)$. The archimedean inequality for $W_{k,1}$ gives $L_B(k,E)\le H$ for every test. Conversely at each fixed $k$ the integer $W_{k,1}$ has only finitely many prime divisors, and each has finite valuation. The good primes and positive counts in (2) therefore form an admissible finite $E$ at each $k$. Along the sequence attaining (2), $L_B(k,E)$ tends to $H$.

All the precisions can also be read from **one integer matrix at each $k$**. Form the divided difference $G_k(X)$ by substituting $Y=D_k(X)$ in $(Q(Y)-Q(X))/(Y-X)$, taking the polynomial quotient before substitution. Let $T_k$ be multiplication by $G_k$ on $\mathbb Z[X]/(Q)$ in the power basis. At the native trace $t_i$ its eigenvalue is $\prod_{j\ne i}(D_k(t_i)-t_j)$, so $\det T_k=W_{k,1}$. At a good prime the matrix diagonalizes over the integers of the unramified splitting field, since the trace Vandermonde is a unit there. For each label at most one of the other labels can match even modulo $p$. Its eigenvalue therefore has valuation at least $b$ exactly when there is a counted match at precision $b$. Writing $d_1\mid\cdots\mid d_s$ for the positive Smith invariant factors of $T_k$ yields
```math
 c_{p,1}(k)=\deg\gcd(\bar Q,\bar G_k),\qquad
 c_{p,b}(k)=\#\{i:p^b\mid d_i\}.
```
Indeed the determinantal divisors of the matrix are unchanged up to units under this integral diagonalization, so the valuations of its Smith entries are precisely the sorted eigenvalue valuations at these primes. This gives an ordinary polynomial gcd at the first level and gcds of integer minors at every higher level.

For the quartic example, $p=43$ and $k=760$ give $c_{43,1}=c_{43,2}=1$ and $c_{43,3}=0$. The trace root $32\bmod43$ lifts successively to $75\bmod43^2$ and $3773\bmod43^3$; the other root is its complement to one. The recurrence for $D_k$ gives $D_{760}(3773)+3773-1\equiv22188=12\cdot43^2\pmod{43^3}$. At the other lift $75735\bmod43^3$ the corresponding remainder is $9939\not\equiv0\pmod{43}$. Thus this prime contributes two copies of $\ln43$ to the full congruence count.

In particular a class of these factors has a uniform logarithmic measure gap **if and only if** there is a single $h>0$ such that every factor passes $L_B(k,E)>h$ for some finite choice of $k,E$. In the forward direction choose any $h$ strictly below the uniform gap. The converse follows from the pointwise lower bound. For each fixed factor the test can approximate its measure arbitrarily well. A uniform positive threshold across the remaining pattern has yet to be proved. Precision beyond $p$ matters in this equivalence because a simple residue coincidence alone can have valuation greater than one.
