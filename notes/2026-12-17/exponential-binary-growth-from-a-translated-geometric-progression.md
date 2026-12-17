# Exponential binary growth from a translated geometric progression

Fix $0\le\theta<1/2$. On a set of primes $p$ of relative natural density one, the following holds simultaneously for every $x\in\mathbb F_p^\times$ of order at least $n=\lceil\log_2p\rceil$. If more than $J_\theta$ distinct powers among $1,x,\ldots,x^{n-1}$ belong to a progression

~~~math
               c+t\{1,z,\ldots,z^{L-1}\},\qquad
               c,t,z\in\mathbb F_p^\times,\qquad 1\le L\le p^\theta,
~~~

then the inverse collision probability of the ordinary binary sums satisfies

~~~math
                  K_{n-1}(x)>
                     \frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.              \tag{1}
~~~

Here $K_m(x)=1/\Pr(S=S')$ for independent sums of the first $m$ powers with independent fair binary digits. By Cauchy–Schwarz the number of distinct sums of the first $n$ powers is at least $K_{n-1}(x)$. Thus (1) is $\exp((\tfrac12\ln 2-o(1))n)$ growth at the original multiplier. The progression ratio and the nonzero translate may be chosen after $p$ and $x$. A translate of zero permits the progression ratio $z=x$ itself.

## Sparse sums and several progression ratios

Fix integers $b\ge0$ and $k\ge1$. Write $`I_x=\{1,x,\ldots,x^{n-1}\}`$ and let $\Sigma_k(x)$ be the set of sums of at most $k$ signed powers from $I_x$, allowing repeated sites. In particular $`\Sigma_0(x)=\{0\}`$. Take a subgroup $H\le\mathbb F_p^\times$, nonzero $t,z_1,\ldots,z_b$, and positive integers $L_i$. Consider

~~~math
      P=tH\prod_{i=1}^b\{1,z_i,\ldots,z_i^{L_i-1}\},\qquad
      |H|\prod_{i=1}^bL_i\le p^\theta .                                  \tag{2}
~~~

The factors may overlap. The bound in (2) is on the indicated product of lengths. There is a constant $J=J_{k,b,\theta}$ such that on a density-one set of primes, for every eligible $x$ **failing** (1) and every $c\in\mathbb F_p$, the intersection $B=\Sigma_k(x)\cap(c+P)$ satisfies the following.

* $B-c$ is contained in a union of at most $J$ multiplicative dilates of $I_x$.
* If $c\notin\Sigma_{k-1}(x)$, then $|B|\le J$.
* If $b=0$, then $|B|\le J$ for every $c$.

Taking $b=k=1$, $`H=\{1\}`$ and restricting $\Sigma_1(x)$ to $I_x$ proves the headline. For $b=0$ the bounded intersection applies to an arbitrary translate and needs no measured product collision among its points. The earlier affine-coset result used an observed equality of two short products to lift an arbitrary center. Here two applications of the pigeonhole principle handle the unknown center and the multiplicative rank, including when $b>0$. [Earlier affine-coset bounds](which-multiplicative-cosets-contain-many-translated-sparse-subset-sums.md)

## Counting products in the finite field

Work on $D<p<2D$ with $D=2^{n-1}$ and put $R=(2D)^\theta$. Outside a set of $o(D/\ln D)$ primes in this dyad, each eligible mark failing (1) is the reduction of a nontorsion algebraic unit $\alpha$ from a common catalogue of $D^{o(1)}$ minimal polynomials. Its degree $d\le n$ and its log Mahler measure $d h(\alpha)$ is bounded absolutely, where $h$ is absolute logarithmic height. Choose the corresponding place of $K=\mathbb Q(\alpha)$ over $p$. Its residue field contains $\mathbb F_p$, and $\alpha$ reduces there to the specified $x$. The argument uses only the sparse tapes evaluated at the same $\alpha$. No injectivity of reduction on the ordinary binary sums is needed. [Square-root catalogue and cyclotomic exclusion](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

Choose an integer $r>b$ such that $\theta(2r+3)/(r-b)<1$. For $R\ge1$ put

~~~math
                T=\left\lceil\big(2(2r+1)^b R\big)^{1/(r-b)}\right\rceil.
~~~

Take any $r$ ratios $`y_i=u_i/u_*`$ of members of $P$ to an anchor in $P$. Products $\prod_i y_i^{v_i}$ with $0\le v_i\le T$ take at most $R(2rT+1)^b$ distinct values. In each progression coordinate the exponent in one ratio has magnitude at most $L_j-1$, so the product has at most $(2rT+1)L_j$ possible exponents. The subgroup part contributes at most $|H|$ values. By the choice of $T$ there are $(T+1)^r>R(2rT+1)^b$ possible tuples. Thus some nonzero $v\in\mathbb Z^r$ with $\max_i|v_i|\le T$ satisfies $\prod_i y_i^{v_i}=1$ in the finite field. All choices of progressions in (2) use the same exponent budget.

## Recovering a center in a number field

If $|B|\le r$, enlarge $J$ to cover all the assertions. Suppose $B$ contains $r+1$ distinct residues. Represent them by sparse tapes at the chosen source with values $s_0,s_1,\ldots,s_r\in K$. Write $\bar s_i$ for their residues. Apply the product count to the ratios $(\bar s_i-c)/(\bar s_0-c)$. For the resulting $v$ put $v_0=-\sum_{i=1}^r v_i$ and form

~~~math
       f(Z)=\prod_{v_i>0}(Z-s_i)^{v_i}
                 -\prod_{v_i<0}(Z-s_i)^{-v_i},\qquad 0\le i\le r.        \tag{3}
~~~

The two products have equal degree at most $rT$. Their reductions are different polynomials: their nonempty lists of roots are disjoint since the $\bar s_i$ are distinct. Hence the reduction of $f$ is nonzero and has $c$ as a root. Over an extension of the marked place there is a root $\beta$ of $f$ reducing to $c$. In fact all coefficients are integral locally and at least one is a unit. Split $f$ in the local algebraic closure, normalizing each root factor to $Z-\xi$ for integral roots and to $1-Z/\xi$ for $|\xi|>1$. All factors have Gauss norm one, so the remaining scalar is a unit. The latter factors reduce to constants and some integral root reduces to $c$. This holds even if the degree of $f$ drops on reduction.

For each source enumerate all $r+1$ tapes, all $O_r(T^r)$ allowed vectors and the roots of every resulting nonzero nonconstant polynomial (3), up to conjugacy over $K$. A tape has at most $k$ signed terms, so there are $O_k(n^k)$ choices and $h(s_i)\le(n-1)h(\alpha)+\ln(k+1)$. Write $B_0=1+n h(\alpha)+\ln(k+1)$. Expanding the products at each place gives projective coefficient height $O_r(T B_0)$ for $f$. Indeed each factor has local norm at most $\max(1,|s_i|)$ at finite places and coefficient one-norm at most $2\max(1,|s_i|)$ at archimedean places. The subtraction costs at most another $\ln2$ in height. The sum of the heights of the roots, counted with multiplicity, is at most the projective coefficient height plus $\ln(rT+1)$ by the finite-place Gauss norm, the archimedean coefficient bound on Mahler measure and the product formula. In particular $h(\beta)\ll_r T B_0$. Across the conjugacy representatives of the roots of a single $f$,

~~~math
                          \sum_\beta [K(\beta):\mathbb Q]\le drT.        \tag{4}
~~~

Using one representative per class still allows the chosen marked place to be extended so that this representative reduces to $c$. A conjugacy over $K$ transports the extending place and fixes each sparse tape.

## A second relation bounds the multiplicative rank

For a candidate center $\beta$ put $L=K(\beta)$. At an actual hit choose a single extension of the marked place as above and one sparse tape $s$ lifting each distinct point of $B$. The centered native representatives $z=s-\beta$ are nonzero units at this place and reduce to the desired members of $P$. Fix any one of them as $`z_*`$. Outside another $o(D/\ln D)$ primes, the group generated by all native ratios $`z/z_*`$ has rank less than $r$.

If its rank were at least $r$, some $r$ of these generators $`y_i=z_i/z_*`$ would be multiplicatively independent in characteristic zero. In the finite field the product count supplies a second nonzero vector $v'$ of maximum coordinate at most $T$ with $\prod_i\bar y_i^{v'_i}=1$. Then

~~~math
             \gamma=\prod_i y_i^{v'_i}-1\ne0,\qquad
             h(\gamma)\ll_r T^2 B_0,
~~~

and $\gamma$ reduces to zero at the chosen place of $L$. The sum of $\ln p$ over all rational primes where such a fixed nonzero $\gamma$ has positive valuation at some place is at most $[L:\mathbb Q]h(\gamma)$. This is the finite-place contribution to the height of $1/\gamma$, so denominators at other places are allowed.

For each choice of the first tapes and vector, sum this bound over the candidate centers using (4). For the second relation there are at most $O_{k,r}(n^{k(r+1)})$ new tape choices and $O_r(T^r)$ vectors. Only nonzero values $\gamma$ need be counted; omit undefined ratios. Including both sets of tapes and vectors and the entire catalogue, the resulting log weight of rational primes is at most

~~~math
             D^{o(1)} T^{2r+3}
              \le D^{\theta(2r+3)/(r-b)+o(1)}=o(D).
~~~

Here $d B_0=O_k(n)$, since $d\le n$ and $d h(\alpha)$ is bounded. In particular the count has no factors for the number of possible $c,t,H$ or $z_j$. Their effect entered through the finite-field product count. Removing these primes proves the rank assertion for every remaining observed intersection.

## From the rank bound to individual sparse hits

Generate a multiplicative group $G$ by the native ratios together with $`z_*,\alpha,-1`$, and $\beta$ if nonzero. Its rank is at most $r+2$. Each centered native hit has the form $z=-\beta+\sum_{i=1}^j\epsilon_i\alpha^{e_i}$, where $j\le k$ and $0\le e_i<n$. Omit $-\beta$ if it is zero. In this relation select a minimal vanishing subsum that contains $-z$. It has no proper nonempty vanishing subsum, since deleting any vanishing part disjoint from $-z$ would contradict minimality as well. Dividing the other terms by $z$ gives a nondegenerate solution of $u_1+\cdots+u_m=1$ in $G^m$, with $1\le m\le k+1$. The unit equation theorem bounds the number of ordered solution tuples in terms of $k,r$ alone, because $G^m$ has rank at most $m(r+2)$. The one-term equation has just one solution. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

If the selected subsum contains $-\beta$, the coordinate $-\beta/z$ determines $z$, giving boundedly many distinct possibilities. Otherwise it contains a coordinate $\pm\alpha^{e_i}/z$. Each such value places $z$ among $b_0\alpha^e$ with one of boundedly many $b_0$ and $0\le e<n$. The used multipliers and singleton values have nonzero reduction. This proves the covering assertion.

If $c\notin\Sigma_{k-1}(x)$, then $\beta\ne0$. A selected subsum omitting $-\beta$ would use at least one power to give $z$. The complementary vanishing sum would express $\beta$ as at most $k-1$ signed original powers. Reduction gives the excluded representation of $c$. Only the boundedly many singleton values can therefore occur. This proves the second assertion.

For $b=0$, take $\nu=(1/2-\theta)/2$. From the same catalogue delete primes where $\alpha^j-1$ has positive valuation at some place for $1\le j\le(2D)^{1/2-\nu}$. Each difference is nonzero and has log norm at most $d\ln2+j d h(\alpha)$, so the total prime log weight is $D^{1-2\nu+o(1)}+D^{1/2-\nu+o(1)}=o(D)$. At every surviving mark failing (1), the order of $x$ exceeds $p^{1/2-\nu}$. Its image in $\mathbb F_p^\times/H$ consequently has order greater than $p^\nu>n$ for large $p$. Each of the boundedly many dilates of $I_x$ supplies at most one point in $tH$. All prime deletions were $o(D/\ln D)$ per dyad, proving the density assertion.

For general $b$ and $c\in\Sigma_{k-1}(x)$ the theorem supplies the covering by power progressions. Whether every multiplier that fails (1) can be forced into a contradiction by such an intersection remains open.
