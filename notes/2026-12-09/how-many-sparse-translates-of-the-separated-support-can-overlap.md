# How many sparse translates of the separated support can overlap

Let $n=\lfloor\log_2p\rfloor$, $y\in\mathbb F_p^\times$, fix $k\ge2$, and put $m=n-k$. Suppose no signed subset sum on sites $k,\ldots,n-1$ equals one. The binary words on the first $m$ sites with successive ones at least $k$ apart then have distinct readings at $y$. Put $t_k=\ln\lambda_k$, where $\lambda_k^k=\lambda_k^{k-1}+1$, and let $K_n$ be the full ordinary binary support size. [Separated-word count and collision normalization](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md)

Suppose $\ln K_n\le nt_k+o(n)$ along a sequence of such marks. Then there are a set $J$ of $d\to\infty$ separated sites, with $d=o(n)$, a set $U$ of an unbounded number of distinct binary readings on $J$, and a set $V$ of $\exp(nt_k-o(n))$ distinct prime residues such that
```math
          V-U\subseteq C_J,
           \qquad C_J=\{W(y):W\text{ is }k\text{-separated on }
                    [0,m)\setminus J\}.
```
Every difference in that inclusion has a unique separated representative avoiding $J$. Thus all the translates $u+C_J$ for $u\in U$ contain the same near-full set of prime endpoints in logarithmic size. This assertion concerns the smaller separated support, with a forbidden set of original sites.

Choose $J$ at mutual distances at least $k$ on sites $i\le m-2$. For every such site $i$, successively forbidding $i$ leaves at least $3/5$ of the previously permitted separated sets. For each set occupying $i$, first delete $i$ to get a distinct $i$-absent set also avoiding $i+1$. Secondly move $i$ to $i+1$, clearing $i+k$ if present. This is valid since $i+1$ is available and $i+k$ is the only possibly conflicting old site. Its image is disjoint from the first family and the map has at most two preimages. The ratio of $i$-absent sets to $i$-present sets is consequently at least $3/2$. With $A$ the binary readings on $J$, separated injectivity now yields
```math
             |C_J|\ge(3/5)^d\lambda_k^m,\qquad |A|=2^d .
```
Every element of $A+C_J$ has an ordinary word on the original first $m$ sites.

Put $\Delta_n=\max(0,\ln K_n-mt_k)$. Take $d=o(n)$ with $d\to\infty$ and $\Delta_n=o(d)$, which is possible by the assumed upper bound. In the graph joining $a\in A$ to each $a+c$, $c\in C_J$, the right side has at most $K_n$ elements. The average right degree is at least
```math
             |A||C_J|/K_n\ge (6/5)^d e^{-\Delta_n}.
```
Choose any integers $r\to\infty$ with $rd=o(n)$ and $r=o((6/5)^d e^{-\Delta_n})$. Remove right vertices of degree below half the average. At least half the edges remain. For each remaining vertex its number of ordered $r$-tuples of distinct incident edges is at least its degree times $(|A||C_J|/(4K_n))^{r-1}$ eventually. Averaging over at most $|A|^r$ ordered left tuples gives one tuple $U$ of distinct elements with at least
```math
           \tfrac12 |C_J|\left(|C_J|/(4K_n)\right)^{r-1}
                    \ge \exp(nt_k-o(n))
```
common neighbors, as required. The count allows any preassigned $J$ meeting the indicated spacing and size conditions. A similar shared-residue estimate at the critical algebraic slope gives three fixed skeletons simultaneously. [Critical readings and shared prime residues](how-many-critical-algebraic-readings-one-erased-prime-fiber-must-contain.md#shared-prime-residues-for-two-critical-readings)

There is a local restriction on all representations counted in this proof. For a common endpoint $v$, let $W_u$ be the unique separated word avoiding $J$ that reads $v-u$, and let $A_u$ be the binary word on $J$ reading $u$. For different $u,u'$ there are sites $j\in J$ and $i\notin J$ at distance less than $k$ such that
```math
              (A_u(j)-A_{u'}(j))(W_u(i)-W_{u'}(i))=1.
```
Indeed the signed difference $A_u+W_u-A_{u'}-W_{u'}$ vanishes at $y$. If both its positive and its negative sites were $k$-separated, normalizing the first differing site in this comparison of width-$`m`$ separated words would give one on the retained tail. A violation of separation within a sign can occur only across $J$ and its complement, which proves the assertion. In particular at each $v$ the words $W_u$ all differ on the set of at most $(2k-2)d$ sites outside $J$ adjacent within distance $k-1$ to $J$. This holds even though the near-full set of $v$ and the forbidden sites are common to the entire family.

## A proper binary progression on disjoint sparse blocks

Put $q_k=\lambda_k^{-1}$ and
```math
       \rho_k=\frac{q_k^k}{q_k+kq_k^k},\qquad
       \eta_k=-\log_2(1-\rho_k).
```
For any fixed $r$ with $(2^r-1)\eta_k<1$, one may choose $U$ to consist of **all $2^r$ vertices of one proper affine binary progression**, with its $r$ directions signed words on disjoint subsets of $J$. Every one of the same $\exp(nt_k-o(n))$ endpoints in $V$ admits its unique separated $C_J$ reading after subtraction of any of those vertices. At $k=12$ the conclusion holds for $r=3$. Since $\rho_k\sim1/k$ as $k\to\infty$, the available rank grows as $\log_2 k+O(1)$.

Choose the preceding $d$ and place the $J$ sites with separations from one another and from the boundary tending to infinity; this is possible since $d=o(n)$. Uniformly at each step of forbidding these sites, the proportion of remaining separated sets occupied at the next site is $\rho_k+o(1)$. To verify this, surround the site by an interval of radius tending to infinity that excludes all the other prescribed sites. Condition on any possible separated configuration outside this interval, including previous exclusions. At most $k-1$ sites at each end are now forbidden by the outside ones. Within the remaining interval, with $u$ available positions to the left of the central site and $w$ to its right, its occupation probability under the uniform separated law is exactly
```math
               \frac{N_k(u-k+1)N_k(w-k+1)}{N_k(u+w+1)} .
```
Here $N_k(L)$ counts separated words on $L$ sites. Its generating function is $(1+z+\cdots+z^{k-1})/(1-z-z^k)$. The first pole $q_k$ is simple and the only pole of its modulus, by equality in the triangle inequality for $z+z^k=1$. Therefore $N_k(L)\sim c_k q_k^{-L}$ with $c_k=q_k^{1-k}/(q_k+kq_k^k)$. Substitution gives the claimed limiting probability, uniformly for the possible boundary removals. Multiplication of the conditional avoidance probabilities now gives
```math
              |C_J|=N_k(m)(1-\rho_k)^{d+o(d)} .
```

As before, at least half the edges lie at right vertices of degree at least $2^d|C_J|/(2K_n)$. There are at least $|C_J|/2=\exp(nt_k-o(n))$ such vertices, since each has degree at most $2^d$. For each of them the sparse bit patterns reading its left neighbors form a subset of the $d$-cube of density at least $2^{-(\eta_k+o(1))d}$.

Partition $J$ in advance into $r$ disjoint blocks with proportions strictly greater than $2^{i-1}\eta_k$ in block $i$, which the assumed strict sum inequality allows. A set of density $\delta$ in $X_1\times\cdots\times X_s$, with $\delta |X_1|\ge2$, has two distinct first coordinates whose common section has density at least $\delta^2/2$. Indeed the average of $h(h-1)$ over the remaining coordinates, with $h$ the size of a first-coordinate section, is at least $\delta |X_1|(\delta |X_1|-1)$. Divide by $|X_1|(|X_1|-1)$. Apply this step to the binary options on each of the first $r-1$ blocks in turn, leaving at least two options on the final block. The density exponent before processing block $i$ is at most $(2^{i-1}\eta_k+o(1))d$, so every step is valid. For each of the above right vertices there are thus two choices on each block such that all combinations are left neighbors. There are at most $2^{2d}$ possible lists of pairs across the prescribed blocks. One of these lists therefore works simultaneously for $\exp(nt_k-o(n))$ right vertices. Distinct combinations have distinct prime readings by separation of $J$, which proves properness.
