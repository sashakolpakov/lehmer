# A binary growth bound from the parity of ternary collisions

Let $A$ be the subset sums of the first $n$ powers of $x\in\mathbb F_p^\times$, starting at one, at any odd prime. Put $g=(\ln|A|)/n$ and $K=|A+A|/|A|$. A ternary word uses digits zero, one and two. Take an irreducible reciprocal binary polynomial $f$ of degree $2m$ dividing the coefficientwise reduction modulo two of **every difference of two ternary words with the same endpoint**. Put $q=2^m$, let $r$ be the multiplicative order of $T$ modulo $f$, and set $B=\min(n,r)$. These are tests on the original finite group. There is no requirement that the minimal polynomial of a characteristic-zero lift remain irreducible modulo two.

Fix $0<\eta<1/2$ and any integer $k>1+1/(2\eta)$. Uniformly when $B\ge q^{1/2+\eta}$ and $q\to\infty$,

~~~math
              \ln K \ge 2\ln q-kg-o(1).                                      \tag{1}
~~~

In particular $B\ge q^{3/4}$ and $K\le q^2/2$ give $|A|\ge \exp((\ln2-o(1))n/4)$. Here $K$ may tend to infinity. For each fixed $\lambda>0$, $B\ge\lambda q$ allows $k=3$ and the denominator four improves to three. The same estimates hold for a pair of distinct reciprocal irreducible factors of degree $m$ each. Several factors can be used together, even as their number grows. The estimates also apply at the natural prime width $n=\lceil\log_2 p\rceil$. The proof gives an explicit error for each width and includes incomplete periods. For the full norm-one period an earlier argument uses the exact weight enumerator of Zetterberg syndromes. [Full-period formula and the earlier pair bound for subgroups](a-degree-cutoff-from-one-binary-doubling-at-a-full-norm-one-parity-orbit.md)

## A finite entropy inequality for the parity labels

Write $V=\mathbb F_2[T]/f$, $Q=|V|=q^2$ and $\theta=T\bmod f$. For each ternary endpoint its word evaluated at $\theta$ gives the same label in $V$, by the assumed divisibility. For $k$ independent uniform sites $`I_j\in\{0,\ldots,n-1\}`$ let $\mu_k$ be the distribution of $\sum_{j=1}^k\theta^{I_j}$. Then at every prime and width

~~~math
                       \ln K\ge H(\mu_k)-kg.                                \tag{2}
~~~

For a uniform endpoint of $A$, choose its lexicographically least binary word. Let $h_i$ be the conditional entropy of digit $i$ given the preceding digits in the chosen order, so $\sum_i h_i=ng$. If $S$ is a set of sites and $A_{-S}$ is the binary set on its complement, then $\ln|A_{-S}|\ge\ln|A|-\sum_{i\in S}h_i$. Indeed the complementary word is lexicographically least for its partial endpoint, and conditioning on fewer preceding digits can only increase its conditional entropies.

Let $c_v$ be the number of ternary endpoints of label $v$. In any realization take $S$ to be the indices occurring an odd number of times in the sampled tuple. All $2a+\sum_{i\in S}x^i$, $a\in A_{-S}$, have the sampled label $v$ and they are distinct since $p$ is odd. Thus $\ln(c_v/|A|)\ge-\sum_{j=1}^k h_{I_j}$. Averaging and applying the log-sum inequality $\ln\sum_v c_v\ge H(\mu_k)+\sum_v\mu_k(v)\ln c_v$ proves (2). This argument also holds for every finite binary quotient giving consistent ternary labels. [Lexicographic deletion inequality](../2026-12-12/what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#reserving-a-cube-while-keeping-the-other-endpoints)

To find the admissible factors at a prime without enumerating word pairs, propagate reachable ternary endpoints through the sites. Keep one representative of each reached endpoint at each width. Whenever another edge reaches that endpoint, take the binary polynomial difference of its extended representative and the saved one. The gcd of all such differences through the given width has precisely the divisors in the hypothesis. Previous differences can be padded with zeros. Conversely, by induction the difference of any word from its representative is a sum of the recorded differences modulo two, since the last digit cancels when replacing the prefix by its representative. This uses at most $3np$ proposed edges. The zero gcd imposes no divisibility restriction.

## Character bound on the actual window

The roots of $f$ are one Frobenius orbit. Inversion on this orbit is the nonidentity involution, so $\theta^q=\theta^{-1}$. Thus $r\mid q+1$ and every column lies on the norm-one subgroup $U$ of $V^\times$. For a nonzero additive character $\psi$ of $V$ put $s_\psi=n^{-1}\sum_{i<n}\psi(\theta^i)$. One has

~~~math
            |s_\psi|\le b=\min\left(1,\frac{2\sqrt q(3+\ln r)}B\right).
~~~

For each multiplicative character $\chi$ of $U$, Li's degree-one bound gives $|\sum_{z\in U}\chi(z)\psi(z)|\le2\sqrt q$. Here $\chi$ extends to $V^\times$, and the additive character is the trace of a nonzero scalar multiple followed by a nontrivial additive character of $\mathbb F_q$. Averaging the extensions of any character on $\langle\theta\rangle$ gives the same bound for the corresponding complete subgroup sum. For an interval of $b_0\le r$ successive exponents, the Fourier coefficients of its indicator have normalized absolute sum at most $2+\ln r$. The constant coefficient costs at most one, and a nonzero symmetric pair at frequency $j\le r/2$ costs at most $1/j$ by the geometric sum and $\sin(\pi j/r)\ge2j/r$. Split the original width into complete periods and one interval. The complete contribution after normalization is bounded by $2\sqrt q/r$ and the last by $2\sqrt q(2+\ln r)/n$, giving the result. [Wen-Ching Winnie Li, *Character sums over norm groups*, Theorem 2](https://doi.org/10.1016/j.ffa.2004.06.006)

Let $\pi$ be the law of one column. Every atom has mass at most $2/B$. In characteristic two a nonzero sum $z+w$ of two norm-one elements determines their unordered pair, since $zw=(z+w)/(z+w)^q$. Thus four elements of $U$ summing to zero must be paired. For four independent columns this costs at most $3(\sum_z\pi(z)^2)^2\le12/B^2$. Orthogonality gives $\sum_\psi |s_\psi|^4\le12Q/B^2$, with the trivial character included here. Consequently at every $k\ge2$,

~~~math
 \ln K\ge 2\ln q-kg-\ln\left(1+\frac{12q^2}{B^2}b^{2k-4}\right).        \tag{3}
~~~

Indeed $Q\sum_v\mu_k(v)^2=1+\sum_{\psi\ne1}|s_\psi|^{2k}$. The negative log collision probability bounds Shannon entropy from below. On the range of (1), the last logarithm in (3) is at most the logarithm of one plus $O_k((3+\ln r)^{2k-4}q^{1+2\eta-2k\eta})$. The exponent is strictly negative. At $B\ge\lambda q$ the error for $k=3$ tends to zero directly.

## Split reciprocal pairs and simultaneous labels

Suppose $`f=h h^*`$ for two distinct reciprocal irreducible polynomials, each of degree $m$, dividing every reduced difference. Its quotient algebra identifies with $\mathbb F_q\times\mathbb F_q$, with columns $(u,u^{-1})$, $u$ running through a subgroup of $\mathbb F_q^\times$. The same bounds (1)–(3) hold, now with $r\mid q-1$. Indeed the sum of two distinct columns determines both $z+w$ and $z^{-1}+w^{-1}$, so their quotient determines $zw$. In the character bound the complete sum becomes $\sum_{u\ne0}\chi(u)\psi_0(au+b/u)$, where $\psi_0$ is a fixed nontrivial additive character of $\mathbb F_q$. When $ab\ne0$ the twisted Kloosterman bound is $2\sqrt q$, and when just one coefficient is nonzero the ordinary Gauss sum has modulus at most $\sqrt q$. The same completion and fourth-moment proof apply, as does the weight polynomial below. [Weil bound for twisted Kloosterman sums in even characteristic](https://www.sciencedirect.com/science/article/pii/S0022314X02000112)

More generally take pairwise coprime reciprocal polynomials $f_i$ of either of the two types above from the same ternary collisions. Use $q_i=2^{m_i}$ and the local orders $r_i$. Put $R=\mathop{\rm lcm}_i r_i$, $I=\prod_i r_i/R$ and $L=R\lfloor n/R\rfloor$. Assume $n\ge R$, so $L>0$. With $k\ge2$ define

~~~math
               E_i=\frac{3q_i^2}{r_i^2}
                              \left(\frac{2\sqrt{q_i}}{r_i}\right)^{2k-4}.
~~~

Then

~~~math
 \ln K\ge\sum_i 2\ln q_i-\frac nL kg-
          \ln\left(1+I^{2k}\left(\prod_i(1+E_i)-1\right)\right).          \tag{4}
~~~

For every fixed index bound $I\le I_0$ and $r_i\ge q_i^{1/2+\eta}$, the last logarithm tends to zero as $\min m_i\to\infty$ whenever $k>1+1/(2\eta)$. This is uniform in the number of selected polynomials. In fact $E_i\le3\cdot2^{2k-4}q_i^{1+2\eta-2k\eta}$. At any given sufficiently large $m$ there is at most one selected factor of each type. For two of the same type the index of their simultaneous orbit in the product would be $r_i r_j/\mathop{\rm lcm}(r_i,r_j)\ge q^{1+2\eta}/(q+1)>I_0$, an impossibility. Thus summing the errors needs just a geometrically decreasing tail. For example a fixed deficit below $\prod_i q_i^2$, measured as $K\le e^{-\delta}\prod_i q_i^2$, gives $g\ge(\delta-o(1))/(2k)$ since $L>n/2$. At widths divisible by $R$ one can use $k$ in the denominator.

To prove (4), sample sites uniformly from the first $L$ positions. The total deletion cost per draw is now bounded by $ng/L$. The parity columns form a uniform cyclic subgroup of index $I$ in the product of the local orbits. Given a nonempty set $J$ of components, its projected subgroup has index $I_J\le I$. For an additive character supported precisely on $J$, write $s$ for its expectation on this projected subgroup. Expand the subgroup indicator using its $I_J$ multiplicative characters trivial on the subgroup. In each resulting term, the absolute normalized local complete sum, twisted by a character of the local orbit, is at most $2\sqrt{q_i}/r_i$. Hence $|s|\le I_J\prod_{i\in J}(2\sqrt{q_i}/r_i)$.

For four independent columns from the projected subgroup, their joint law is bounded pointwise by $I_J^4$ times that for four independent uniform product-orbit draws. The probability that their sum vanishes is therefore at most $I_J^4\prod_{i\in J}3/r_i^2$ by the local pairing bound. Fourier orthogonality on the product and the preceding supremum bound give $\sum_{\mathrm{supp}=J}|s|^{2k}\le I^{2k}\prod_{i\in J}E_i$. Summing this over nonempty $J$ gives the logarithmic error in (4) by the same entropy argument. When the local orders are pairwise coprime, the Chinese remainder theorem gives $I=1$.

## The weight generating polynomial on an incomplete orbit

For the first $B$ distinct columns let $w(v)$ be the fewest columns with sum $v$. Omit any unreachable labels and define $J(t)=\sum_{v\text{ reachable}} t^{w(v)}$. If $B/q\to\lambda>0$ as $q\to\infty$, then uniformly for $0\le t\le1$,

~~~math
             q^{-2}J(t)\longrightarrow
             \frac{\lambda^2}2 t^2+\left(1-\frac{\lambda^2}2\right)t^3 .
~~~

In fact the difference from this expression using $B/q$ in place of $\lambda$ is $O((B+1)/q^2+q^3(3+\ln r)^2/B^4)$. There are $B$ weight-one labels. Distinct pairs have distinct nonzero sums, so the number requiring exactly two is $\binom B2+O(B)$. Apply the fourth-moment estimate to the first $B$ sites. It gives $Q\sum_v(\mu_3(v)-1/Q)^2\le12Qb^2/B^2$. The fraction of labels invisible to three draws is therefore at most $12Qb^2/B^2$. Any label requiring more than three sites, including an unreachable label, is invisible because repetitions cancel. This proves the approximation. It also shows that a proportion tending to one has minimum weight exactly three when $q^{3/4}\sqrt{3+\ln r}=o(B)$ and $B=o(q)$.

If $n$ is a multiple of $r$ and $r/q\to\lambda>0$, a direct consequence for the measured doubling is

~~~math
 \frac K{q^2}\ge \frac{\lambda^2}2 e^{-2g}
                      +\left(1-\frac{\lambda^2}2\right)e^{-3g}-o(1).
~~~

For each weight layer choose a uniform label and one shortest representing subset, then rotate it uniformly around the full orbit and choose a uniform period in the word. Multiplication by $\theta$ permutes the layer, so the resulting label stays uniform and each site has inclusion probability $w/n$. Deletion and Jensen's inequality give mean class size at least $|A|e^{-wg}$ on that layer. Sum over the layers and use the displayed asymptotic, which is uniform in $t=e^{-g}$. At $\lambda=1$ the leading coefficients agree with the known exact full-period polynomial.

The prime itself need only preserve the ternary labels. For instance if a unit polynomial divides every integer ternary collision difference at a given prime and width, each reciprocal irreducible binary factor of its reduction supplies such labels. To obtain a uniform exponent in every case one would still need to handle primes with no factor meeting the orbit test and the branch where $K$ already exceeds its measured threshold.

## A finite prime calculation with reciprocal factors

Take $p=2^{521}-1$, $n=521$ and let $x$ be any of the six residue roots of Lehmer's degree-ten polynomial $P$. All six have order at least $n$. For each of them one has $K>479$. Here the two reciprocal parity factors are distinct quintics, and the orbit length is 31.

Indeed $M(P)=\tau<1177/1000$. A width-521 ternary difference nonzero at a root of $P$ has nonzero integral norm of absolute value at most $1042^{10}\tau^{520}<p$. Thus every modular collision is a native one and supplies both parity factors. Applying the same norm bound to $T^j-1$ for $1\le j<521$ verifies the order condition. The native embedding-box count gives $|A|\le1043^{10}\tau^{520}<(250/183)^{496}$. On the first 496 sites there are sixteen full periods. Choosing a uniform period and rotating each shortest representation within it gives expected deletion cost at most $w\ln|A|/496$ on a layer of weight $w$. Thus $K\ge J(\exp(-\ln|A|/496))$, with the full period's exact polynomial $J(t)=1+31t+465t^2+527t^3$. At $t=183/250$ this exceeds 479. [Embedding-box bound](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap) · [Degree-ten root and rational upper bound](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

The following PARI/GP certificate checks the prime, roots, cycle, weights and rational margins. The integer 1787 stores the binary coefficients of $P$ with the constant coefficient in the lowest bit. Updating from the previous array of weights uses each site at most once.

~~~gp
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
p=2^521-1;
if(!isprime(p) || #polrootsmod(P,p)!=6,error("prime roots"));
mask=sum(j=0,10,(polcoef(P,j)%2)*2^j);
if(mask!=1787,error("parity mask"));
v=1; W=vector(1024,i,if(i==1,0,32));
for(j=1,31,if(j>1 && v==1,error("short cycle"));W=vector(1024,i,min(W[i],1+W[1+bitxor(i-1,v)]));v*=2;if(v>=1024,v=bitxor(v,mask)));
if(v!=1 || vector(4,j,sum(i=1,#W,W[i]==j-1))!=[1,31,465,527],error("weights"));
u=1177/1000;t=183/250;
if(1042^10*u^520>=p || 1043^10*u^520*t^496>=1,error("width bounds"));
if(1+31*t+465*t^2+527*t^3<=479,error("doubling"));
~~~
