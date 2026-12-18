# The number of middle-layer sums from a balanced cut

Let $w_0,\ldots,w_{n-1}$ be any list in an abelian group, with repetitions allowed. Write $Y$ for the number of distinct subset sums, including zero, and $C$ for the number obtained by selecting exactly $\lfloor n/2\rfloor$ positions. Then
~~~math
                          Y\le 2(n+1)^2 C^{3/2}.                         \tag{1}
~~~
For weights in any cyclic group, a recent sum-difference bound gives
~~~math
                  Y\le 2(n+1)^2 (2C)^\lambda,\qquad
                  \lambda=\frac{20486493787}{14418560416}<1.420842.       \tag{2}
~~~
The exponent $1/\lambda>0.7038$ in the lower bound for $C$ also works when one prescribes exactly half the total of **every** position moment through any fixed degree $d$, with a polynomial loss depending on $d$. Here and below the half-moment conditions are on the integer positions $i$, while the subset sums are taken in the given group.

## The cut and the two sumsets

Suppose $n$ is even. Choose one representative bit string $\epsilon$ for each of the $Y$ endpoints. If $k$ is its number of ones, the integer walk
~~~math
              t\longmapsto \sum_{i=0}^{t-1}(2\epsilon_i-1)
~~~
starts at zero, ends at $2k-n$, and has unit steps. Choose a time $t$ at which it visits $k-n/2$. There are at most $(n+1)^2$ pairs $(k,t)$, so fix a pair accounting for at least $Y/(n+1)^2$ different sums. The number of selected sites in the prefix is then $i_0=(t+k-n/2)/2$. Let $A$ be all sums using $i_0$ sites from the prefix, and let $B$ be all sums using $k-i_0$ sites from the suffix.

The set $A+B$ contains the chosen endpoints. Complementing the suffix changes the cardinality to $i_0+n-t-(k-i_0)=n/2$. Thus **every** pair from $A\times B$ gives a middle-layer endpoint after complementation. Translating $A-B$ by the sum of all suffix weights puts it inside the middle-layer support. In particular,
~~~math
                |A+B|\ge Y/(n+1)^2,\qquad |A-B|\le C .                  \tag{3}
~~~
For odd $n$, deleting the final site costs a factor of at most two in $Y$. The remaining middle layer still has the required cardinality.

For completeness, the elementary inequality $|A+B|^2\le |A-B|^3$ follows as follows. Choose a nonempty $X\subseteq A$ minimizing $K=|X-B|/|X|$. Then $|X-B+T|\le K|X+T|$ for every finite $T$. Indeed add the translates $X+t$ one at a time. If the points of $X$ whose translates were already covered form $U$, the increase on the left is at most $|X-B|-|U-B|\le K(|X|-|U|)$, because every point of $U-B+t$ was already covered on the left. This proves the inequality by summing. Taking $T=-B$ gives
~~~math
       |B+B|\le |X-B-B|\le K^2|X|\le |A-B|^2/|A| .
~~~
Fixing one representation $a+b$ per element of $A+B$ and sending $(a+b,b')$ to $(a-b',b+b')$ injects $(A+B)\times B$ into $(A-B)\times(B+B)$. It follows that $|A+B|\le |A-B|^3/(|A||B|)$, which proves the claimed inequality since $|A||B|\ge|A+B|$. This proves (1). [Petridis's minimal-growth argument](https://arxiv.org/abs/1101.3507)

For (2), Tomar's preprint proves $|X-Y|\le |X+Y|^\lambda$ for finite subsets of torsion-free abelian groups. Use $X=A$, $Y=-B$ in a torsion-free group. In a cyclic group of order $m$, lift $A,B$ separately to sets $\widehat A,\widehat B$ in $[0,m-1]$. Then $|A+B|\le|\widehat A+\widehat B|$. Each difference has at most two lifts in $[-m+1,m-1]$, giving $|\widehat A-\widehat B|\le2|A-B|$. Applying the torsion-free bound to the lifts proves (2). The factor two inside the power can be removed for torsion-free groups. [Tomar, Theorem 1.3](https://hexagonmath.org/pdf/2611.00469v1#page=2)

## Prescribing several exact position moments

Fix $d\ge0$. Take $n$ divisible by $2^{d+1}$ and let $V$ be the number of endpoints from words satisfying
~~~math
        \sum_{i=0}^{n-1}\epsilon_i i^j=\frac12\sum_{i=0}^{n-1} i^j
              \qquad (0\le j\le d),\qquad i^0=1 .
~~~
For some finite $c_d$ depending only on $d$,
~~~math
       \begin{aligned}
        Y&\le (n+1)^{c_d}V^{3/2} &&\text{in every abelian group},
        \\ Y&\le (n+1)^{c_d}V^\lambda &&\text{in cyclic or torsion-free groups}.
       \end{aligned}                                                     \tag{4}
~~~
For arbitrary $n$, the same conclusions apply to the target given by half the moments on the longest initial interval of length divisible by $2^{d+1}$, allowing the entire word for the actual selection. Discarding the last fewer than $2^{d+1}$ positions costs at most a factor $2^{2^{d+1}}$ in $Y$ and a solution on the initial interval extends by zeros.

Use $f_j(i)=\binom ij$ for $0\le j\le d$, a basis for the same polynomial space. Each total $\sum_i f_j(i)$ is even. Indeed on any block of $2^{d+1}$ consecutive positions, take the positions whose offset has even binary digit sum. Their moments agree with those of the other half, by the zero of order $d+1$ at $z=1$ in $\prod_{\ell=0}^d(1-z^{2^\ell})$. This also gives $V\ge1$.

We use a set $R$ of $O_d(\ln(2n))$ reserved positions, constructed below, having the following property. All $f_j$ totals on $R$ are even. Every integer vector $(v_0,\ldots,v_d)$ with $|v_j|\le(d+1)n^j$ is realized by some subset of $R$ as its vector of $f_j$ sums **minus half the totals on $R$**. The construction is needed only for sufficiently large $n$ in terms of $d$. Small $n$ can be covered by increasing $c_d$ since $V\ge1$.

The unrestricted count on the remaining positions is at least $Y/2^{|R|}$. Choose one bit string for each endpoint there. Given such a string, consider the $d+1$ step functions on $[0,n]$ whose values on $[i,i+1)$ are $(2\epsilon_i-1) f_j(i)$ outside $R$, and zero on $R$. By the Hobby–Rice theorem there is a common sign function with at most $d+1$ changes making all the signed integrals zero. Read its signs at an interior point of each unit interval, consistently taking right limits. This gives a sign pattern $\sigma_i$ with at most $d+1$ changes. Only intervals containing a change in their interior can contribute rounding error. Thus
~~~math
          \left|\frac12\sum_{i\notin R}
                     \sigma_i(2\epsilon_i-1)f_j(i)\right|
                        \le (d+1)n^j .                                  \tag{5}
~~~
[Hobby–Rice theorem and Pinkus's proof](https://pinkus.net.technion.ac.il/files/2021/02/hr.pdf)

There are at most $(n+1)^{O_d(1)}$ choices for the sign pattern and the two vectors of selected $f_j$ sums on the positive and negative positions outside $R$. This follows by counting change points and using $0\le\sum_i\epsilon_i f_j(i)\le n^{j+1}$. Fix the most frequent choice. Let $A$ and $B$ be the endpoint sets from all selections having those respective vectors on the two parts. We have $|A+B|\ge Y/(n+1)^{O_d(1)}$. On complementing the negative part, the discrepancy of the resulting moments from half the nonreserved totals is precisely the signed vector inside (5). It is integral by evenness of both the total and the reserved moments and is identical for every pair in $A\times B$. One common selection on $R$ cancels this vector. Thus $A-B$ translated by a fixed element lies inside the prescribed support. Applying the two sumset inequalities above proves (4).

## An integer correction on logarithmically many sites

For each order $0\le j\le d$ choose positive integer steps $h_1,\ldots,h_j$ with distinct subset sums. For $j=0$ this is an empty list. A translated set of their subset sums has alternating moment
~~~math
     \sum_{U\subseteq\{1,\ldots,j\}}(-1)^{j-|U|}
                f_r\left(a+\sum_{\ell\in U} h_\ell\right)
             =\Delta_{h_1}\cdots\Delta_{h_j} f_r(a),
~~~
where $\Delta_h f(a)=f(a+h)-f(a)$. This vanishes for $r<j$, equals $P=\prod_{\ell=1}^j h_\ell$ for $r=j$, and has magnitude at most $P n^{r-j}$ for $j\le r\le d$ if the sites lie in $[0,n-1]$. Indeed $\Delta_h=\sum_{b=0}^{h-1} T_b\Delta_1$ with $T_b$ translation by $b$, and $\Delta_1 f_r=f_{r-1}$ for $r\ge1$. For $j=0$ take $P=1$.

To put this change inside a selection with all moments initially centered, extend the steps to $d+1$ by adjoining
~~~math
             H,2H,\ldots,2^{d-j}H,\qquad H=1+\sum_{\ell=1}^j h_\ell .
~~~
Their combined subset sums are distinct and the largest is $2^{d+1-j}H-1$. On this full translated set start with the even subset-cardinality class of the $d+1$ steps. The preceding difference identity at order $d+1$ makes every baseline moment exactly half the total. On a single translate of the first $j$ steps obtained by fixing all the added choices, interchange the two parity classes there. This changes moment $j$ by $P$ or $-P$, with either sign available since at least one step was added. Lower moments are unchanged and the bound above applies to all higher changes. Each set can also be left at baseline.

We specify disjoint sets of this form inductively in increasing $j$. The desired correction at $j=0$ uses $d+1$ copies for the possible signed units. For each later $j$ suppose earlier choices have already corrected all lower orders. The remaining correction at order $j$ has size at most $C_j n^j$, with $C_j$ depending only on $d$ and the preceding levels. To maintain this bound we will ensure that the sum of the available products $P$ at each order $j$ is $O_d(n^j)$. The higher-moment bound then gives total change $O_d(n^r)$ at each later order $r$ regardless of the choices actually made.

At order $j\ge1$ the steps $1,3,\ldots,3^{j-1}$ give product $G=3^{j(j-1)/2}$. Take $F=2^{j(j-1)/2}$ copies with these steps. Because $G$ is odd, using at most $F-1$ of them matches the required correction modulo $F$. The remainder divided by $F$ is a signed integer of magnitude at most $C'_j n^j$. For each $a=0,\ldots,A$ with $A=\lfloor\log_2(n/2^{d+3})\rfloor$, use the $j$ steps
~~~math
              2^a,2^{a+1},\ldots,2^{a+j-1},
           \qquad P=F(2^j)^a.
~~~
Use $2^j-1$ copies at each scale below $A$ and a sufficiently large constant number at $A$. Indeed the base-$`2^j`$ digits below scale $A$ and the quotient at scale $A$ represent the absolute remainder after division by $F$, and the quotient is bounded in terms of $d,C'_j$ since $2^A>n/2^{d+4}$. Use the common required sign. These products sum to $O_d(n^j)$ by the geometric series, completing the induction.

All the sets can be located before any corrections are chosen. Each of the power-of-two constructions has largest offset at most $2^{d+1+a}-1<n/2$, and the other constructions have bounded size and span in terms of $d$. The total number of sites requested is $O_d(\ln(2n))$. In assigning translates greedily, each used site forbids at most $2^{d+1}$ starting positions for the next set, leaving an available translate among at least $n/2$ choices for sufficiently large $n$. Take $R$ to be their union. This proves the required integer correction property.

## Consequence for the prime quantiles

For $n$-bit primes and the powers of a multiplier of order at least $n^2$, minimize $V$ over the multipliers at each prime. Let $`V_n^*`$ be either the lower $1/\ln(2n)$ quantile or the lower $2^{-n/2}$ quantile over the primes. The ordinary count $Y$ has normalized log quantile converging to $b$, the infimum over nontorsion units of their limiting log binary support rates. Inequality (4) and $V\le Y$ pass to these quantiles by pointwise monotonicity. For every fixed $d$ this yields
~~~math
             b/\lambda
              \le\liminf_{n\to\infty} n^{-1}\ln V_n^*
              \le\limsup_{n\to\infty} n^{-1}\ln V_n^*
              \le b .
~~~
The elementary argument alone gives $2b/3$ on the left. This improves the earlier lower bound $b/2^{d+1}$ for the prescribed moment vector. The equality of the rates at a fixed algebraic unit does not by itself give equality uniformly over multipliers. The uniform lower bound with exponent $b$ and positivity of $b$ remain open. [Ordinary quantile theorem](the-lower-quantile-of-ordinary-subset-sums-over-natural-width-primes.md) · [Prescribed moments and fixed-unit rates](pointwise-mixing-of-fixed-cardinality-subset-sums-of-powers.md#exact-growth-on-the-prescribed-moment-fiber-at-each-fixed-algebraic-unit)

## Allowing the number of moments to grow

There are absolute constants $c,C>0$ such that the comparison (4) holds with $c_d\le\exp(C(d+1)\ln(d+2))$ for all sufficiently large $n$ and
~~~math
                     0\le d\le c\frac{\ln n}{\ln\ln n}.                   \tag{6}
~~~
Consequently the logarithmic overhead is $o(n)$ uniformly after taking $c$ small enough. The same quantile inequalities follow for these growing $d$. Only the reserve construction needs a better bound. The number of patterns and moment vectors used in (5) costs $O((d+1)^2\ln(2n))$ in the logarithm.

Here are details of the refinement. Assume $n\ge2^{10(d+1)}$, which holds throughout (6) for sufficiently large $n$. At order $j\ge1$ use the following products, always implementing the changes by parity switches as above.

* The first scales use $h_{\ell+1}=2^{a+\ell}$ for $0\le\ell<j$ and $0\le a\le d+1$. Add the extra steps by the original $H$ rule. Their products are $F2^{aj}$.
* The larger scales use $h_{\ell+1}=2^a+2^\ell$ for $0\le\ell<j$, and $h_{\ell+1}=2^\ell$ for $j\le\ell\le d$, with $d+1\le a\le\lfloor\log_2(n/(4j))\rfloor$. These subset sums are distinct since their residues modulo $2^a$ identify all chosen steps by binary digits. The span is at most $n/4+2^{d+1}-1<n/2$. Successive products of the first $j$ steps have ratio at most $2^j$. The first such product is at most $2^j$ times the largest first-scale product, and the largest available product is at least $(n/(8j))^j$.
* To deal with residues, for each $\ell=j-1,\ldots,1$ use first $j$ steps $2^u$ for $0\le u<\ell$ and $3^u$ for $\ell\le u<j$. They are superincreasing. Extend by the original $H$ rule. Their product $P_\ell$ has exactly $\ell(\ell-1)/2$ factors of two. The span in this family and at the first scales is at most $2^{3(d+1)}$, by the formulas for the steps.

Suppose the correction needed at order $j$ is at most $C_j n^j$ in absolute value. The first two families sorted together begin at $F$ and have consecutive ratios at most $2^j$. Use a greedy expansion of the absolute correction from largest to smallest with the required sign. It uses at most $C_j(8j)^j$ copies of the largest product and at most $2^j$ at each lower scale, leaving a signed remainder of magnitude below $F$.

Use the third family in increasing order $\ell=1,\ldots,j-1$ to match the remainder. The input residual at step $\ell$ is a multiple of $2^{\ell(\ell-1)/2}$, and subtracting $a_\ell P_\ell$ with $0\le a_\ell<2^\ell$ makes it divisible by $2^{\ell(\ell+1)/2}$. This uses invertibility of the odd part of $P_\ell$ modulo $2^\ell$. The remaining multiple of $F$ has magnitude at most $F+2^j 3^{j(j-1)/2}$, so a second signed expansion using just the first scales suffices. Indeed this bound is at most $2^j F2^{j(d+1)}$, allowing at most $2^j$ additional copies at each scale. For $j=1$ there is no residue correction.

It is enough to bound the products actually used for a change, since all unused sets remain exactly centered. The total magnitude of products used at order $j$ is at most $C_j n^j+2F+2^{j+1}3^{j(j-1)/2}\le(C_j+1)n^j$. Hence one may take $C_0=d+1$ and $C_j=d+1+\sum_{i<j}(C_i+1)$, in particular $C_j+1=(d+2)2^j$. The number of sets to reserve, including all copies needed in the worst case, is at most $\exp(O((d+1)\ln(d+2)))\ln(2n)$. Each uses $2^{d+1}$ sites. Even after the factor $2^{d+1}$ in counting forbidden translations, the total is $o(n)$ in (6) for sufficiently small $c$. The original disjoint placement argument therefore applies. If a final incomplete block is discarded, $2^{d+1}$ further sites suffice to account for its cost. This proves the stated bound.
