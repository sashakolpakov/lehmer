# Covering parity classes of cyclic subset sums with short masks

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and let $A$ consist of the subset sums of the first $n$ powers of $x$, starting at one. Put $g=(\ln|A|)/n$ and $K=|A+A|/|A|$. Choose a nonconstant monic polynomial $F\in\mathbb F_2[T]$ with $F(0)=1$ which divides the reduction modulo two of every difference of two words in $`\{0,1,2\}^n`$ having equal sums at $x$. This is a finite condition on the original prime. For example, any factor of the reduction of an integral monic polynomial dividing all these word differences qualifies.

Write $F=\prod_i f_i^{e_i}$ with distinct irreducible $f_i$, $d_i=\deg f_i$, $D=\deg F$ and $r_i$ the multiplicative order of $T$ modulo $f_i$. Fix $0<\delta<1$ and a positive integer $s$. For all sufficiently large $n$ depending only on $\delta,s$, suppose

~~~math
       \sum_i e_i\le s,\qquad
       \min(n,r_i)\ge 2^{\delta d_i}\quad\text{for every }i .
~~~

There is a constant $C_{\delta,s}$, independent of the prime, the degrees, and the orders, such that

~~~math
                 \ln K\ \ge D\ln2-C_{\delta,s}g.                     \tag{1}
~~~

In particular $K\le 2^{D-1}$ forces $|A|\ge 2^{n/C_{\delta,s}}$. At a sequence with $g\to0$, every qualifying $F$ must satisfy $K\ge(1-o(1))2^D$. This applies to a prefix much shorter than a full period, and to powers of irreducible factors or different factors of the same order. The previous norm-one estimate has much smaller constants at long periods. Its character-sum proof requires a prefix longer than a fixed power above the square-root threshold in the norm-one parameter. [Earlier norm-one and split-pair estimates](how-a-parity-factor-of-ternary-collisions-bounds-growing-doubling.md)

## Covering a field using a bounded number of sites

Fix a constant $c>0$. In $E=\mathbb F_2[T]/f$ of size $Q=2^d$, put $\theta=T\bmod f$ and $r=\mathop{\mathrm{ord}}(\theta)$. If $\min(n,r)\ge Q^\delta$, every element of $E$ is a sum of at most $k_{\delta,c}$ powers $\theta^j$ with $0\le j<cn$, for sufficiently large $n$ depending only on $\delta,c$. Here is an elementary construction using ratios of differences. Sum-product covering for arbitrary finite fields has also been studied in finite-field Waring problems. [Glibichuk, *Sums of powers of subsets of an arbitrary finite field*](https://doi.org/10.1070/IM2011v075n02ABEH002534)

Let $B\subset E$ contain zero and one. Suppose each of its elements is a sum of at most $k$ powers with exponents below $L$. Let $R$ be the ratios $(a+b)/(u+v)$ with $a,b,u,v\in B$ and $u\ne v$. If $R\ne E$, it cannot be closed under both $z\mapsto z+1$ and $z\mapsto\theta z$. Indeed, closure gives equality under both permutations. Conjugating translation by multiplication gives invariance under translation by every $\theta^j$. These powers span $E$ over $\mathbb F_2$. Thus there exists $y\notin R$ of the form $1+z$ or $\theta z$ with $z\in R$. The map $(a,b)\mapsto a+yb$ on $B^2$ is injective. Multiplication by the denominator of $z$ puts the whole image among sums of at most $6k^2$ powers with exponents below $2L$. For the first form the denominator has two entries of $B$ and the numerator at most four. For the second form the numerator is $\theta$ times a sum of two entries, adding at most one to the product exponents.

If $R=E$, average over $y\in E$ the collision count of this same map. Equal second entries contribute $|B|^2$ ordered pairs of pairs, and distinct second entries contribute at most $|B|^4/Q$ on average. Some $y$ therefore has image size at least $Q|B|^2/(Q+|B|^2)$ by Cauchy–Schwarz. Clearing its denominator again puts the image in the indicated larger set. In both cases, if $|B|\le\sqrt Q$ the new set has size at least $|B|^2/2$. If $|B|>\sqrt Q$, necessarily $R=E$, and the new set has more than $Q/2$ elements. Adding it to itself covers $E$.

For explicit bounds on the number of iterations, let $b$ be the least power of two at least $1/\delta$ and $j=\log_2 b$. Take $L=\lfloor\min(r,cn)/(2b)\rfloor$ and start with zero and the first $L$ powers. Their number is $L+1$. For $Q$ sufficiently large in terms of $\delta,c$, one has $(L+1)/2\ge Q^{\delta/2}$. After at most $j$ enlargements the size exceeds $\sqrt Q$, since the iterated lower bound while below that threshold is $2((L+1)/2)^b$. One more enlargement followed by addition covers the field. The final exponents are below $2bL\le cn$ and the number of terms is at most $2\cdot6^{2b-1}$. For the bounded remaining degrees take the power basis, whose $d$ elements use only exponents below $d$. This gives a uniform $k_{\delta,c}$ in all degrees once $n$ is sufficiently large.

## Separating factors and lifting repeated factors

For each $i$, choose a polynomial representative $P_i(a)$ of every element $a$ of the field $E_i=\mathbb F_2[T]/f_i$ using the preceding cover. Its number of terms is at most $k=k_{\delta,c}$ and its exponents are below $cn$. Choose the representatives of zero, one and $T\bmod f_i$ to be $0,1,T$, respectively. These field elements are distinct because the order hypothesis excludes degree-one factors. Take $n$ sufficiently large that $1<cn$.

Consider all polynomials

~~~math
 P_i(a)+P_i(b)+P_i(a+b),\qquad
 P_i(a)P_i(b)+P_i(ab).
~~~

All are divisible by $f_i$, have fewer than $2cn$ as exponent bound and have at most $u=3k+k^2$ terms. For each $j\ne i$ at least one, called $B_{ij}$, is nonzero modulo $f_j$. Otherwise evaluating the representatives modulo $f_j$ would give a unital ring homomorphism $E_i\to E_j$ sending the class of $T$ to the class of $T$. This would force $f_j\mid f_i$. If $e_i>1$, at least one such polynomial $B_{ii}$ is nonzero modulo $f_i^2$, by the same argument with target $\mathbb F_2[T]/f_i^2$. In that ring $f_i$ evaluated at the class of $T$ is nonzero.

For each $j$ take $C_j=\prod_{i\ne j}B_{ij}^{e_i}$. It kills every component other than $j$ in the Chinese remainder decomposition and is a unit in $\mathbb F_2[T]/f_j^{e_j}$. Every element in that component has a representative of the form

~~~math
             C_j\sum_{0\le a\lt e_j} P_j(u_a) B_{jj}^{a},
             \qquad u_a\in E_j ,
~~~

with the $a=0$ term interpreted as $P_j(u_0)$ even when $B_{jj}$ is undefined. First divide the target by $C_j$ in the local ring. Choose $u_0$ to match its residue modulo $f_j$. After matching through $f_j^a$, multiplication by $B_{jj}^a$ sends arbitrary residues modulo $f_j$ onto the successive layer $(f_j^a)/(f_j^{a+1})$, since $B_{jj}$ is divisible exactly once by $f_j$. Thus $u_a$ matches the next digit. Adding the resulting polynomials over all components covers $\mathbb F_2[T]/F$.

There are at most $s$ summands, each containing one $P$ and at most $s-1$ factors $B$, counted with multiplicity. Take $c=1/(8s)$ and $m=\lfloor n/2\rfloor$. For sufficiently large $n$ this constructs every label as a sum of at most $k'=sk u^{s-1}$ distinct powers from the first $m$ sites. Repeated occurrences cancel in characteristic two. These constants are uniform even when a single field contains copies of the other residue fields.

## Charging the sites to the original binary set

Choose the lexicographically least word for each endpoint of $A$, and choose an endpoint uniformly. Let $h_i$ be the conditional entropy of its bit at $i$ given the preceding bits, so $\sum_i h_i=ng$. A restriction of a chosen word to any set of sites is still lexicographically least for its partial sum on those sites. The partial sum determines the restricted word, and the entropy chain rule therefore gives

~~~math
             \ln|A_{-S}|\ge\ln|A|-\sum_{i\in S}h_i
~~~

for the subset sums on the complement of any mask $S$. The ternary endpoints have well-defined labels in $\mathbb F_2[T]/F$ by the assumed divisibility. Denote the size of label class $v$ by $N_v$. Putting ones on $S$ and using twice any complementary binary word puts $|A_{-S}|$ different endpoints in the class with label $\sum_{i\in S}T^i$, since $p$ is odd.

Take a uniform label $v$ and a representing mask in the first $m$ sites from the construction above. Shift the mask forward by an independent integer $a$ uniform in $[0,n-m]$. Its label $T^av$ remains uniform, since $T$ is a unit modulo $F$. Each original site is included with probability at most $k'/(n-m+1)$. Applying the deletion bound and then Jensen's inequality gives

~~~math
  \ln\frac{|2A|}{2^D|A|}
     \ge \mathbb E\ln\frac{N_{T^av}}{|A|}
     \ge -\frac{k'ng}{n-m+1}\ge-2k'g .
~~~

This proves (1). The argument applies with any verified sparse cover of the first $m$ sites, giving the sharper coefficient $nk'/(n-m+1)$ at the supplied width.

For example, $F=(T^3+T+1)^2(T^3+T^2+1)$ has both residue orders equal to seven, and $T$ has order fourteen modulo $F$. The minimum numbers of sites needed for the 512 labels on one period have generating polynomial $1+14z+91z^2+294z^3+112z^4$. The following direct calculation counts every label, including the repeated-factor component.

~~~python
modulus = 889  # Binary coefficients of F, starting with its constant term.
column = 1
weights = [0] + [15] * 511
for j in range(14):
    assert j == 0 or column != 1
    weights = [min(w, 1 + weights[v ^ column]) for v, w in enumerate(weights)]
    column <<= 1
    if column >= 512:
        column ^= modulus
assert column == 1
assert [weights.count(i) for i in range(5)] == [1, 14, 91, 294, 112]
~~~

When $14\mid n$ and this particular $F$ is available, rotate a shortest mask uniformly in a full period and select a uniform period in the word. For each weight $w$ the labels of that weight are permuted by rotation, and each site has inclusion probability $w/n$. Applying the same entropy estimate separately on each weight layer gives $K\ge 1+14e^{-g}+91e^{-2g}+294e^{-3g}+112e^{-4g}$. In general, larger $K$ and primes without a factor meeting the size and multiplicity hypotheses still require an argument for the unrestricted binary growth question.
