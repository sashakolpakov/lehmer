# Large binary blocks at every corner of an affine cube

Let $A_m(y)$ consist of the binary subset sums of $1,y,\ldots,y^{m-1}$ in $\mathbb F_p$. Write $Y_m(y)=|A_m(y)|$. For $D\ge2$ set $y=x^D$, $S=A_m(y)$ and
```math
                      K=Y_m(x)^D/|S|\ge1.
```
A small value of $K$ forces a pattern inside $S$ that ties its consecutive digits to the omitted residue classes $x^jS$, $1\le j<D$.

Fix $k\ge1$ and put $n=\lceil k/(D-1)\rceil$. At the short-prefix marks defined below, suppose $K\le |S|^{1/(2^{k+1}n)}$. Put
```math
            r=\lfloor m/(8n2^k)\rfloor,\qquad
            \ell=\lfloor m/(8n(k+1))\rfloor .
```
Choose **any** interval $[s,s+r)$ of main-lane sites inside $[0,m)$. In the omitted lanes choose **any** $k$ blocks, each of length $\lfloor m/n\rfloor$, disjoint when they belong to the same lane. Such choices exist by the definition of $n$. For every choice, there are $u,v_1,\ldots,v_k\in\mathbb F_p$ with all the following properties.

* Each $v_i$ is a difference of two endpoints on its specified block in its specified omitted lane.
* The set $S$ contains
```math
           u+y^s A_r(y)+\sum_{i=1}^k\{0,v_i\}.                         \tag{1}
```
  The $2^k$ translates of the long ordinary binary block in (1) are disjoint. The corner cube without this block also occurs, up to translation, in the sum of the selected omitted blocks.
* The addition map on the indicated short binary endpoint sets is injective, so
```math
         \left|y^s A_\ell(y)+\sum_{i=1}^k v_i A_\ell(y)\right|
                        =Y_\ell(y)^{k+1}.                              \tag{2}
```
  At the same time all integer sums $\sum_i a_i v_i$ with $0\le a_i\le\lfloor |S|^{1/(16kn)}\rfloor$ are distinct.

A failure of this configuration for even one prescribed block choice therefore proves $Y_m(x)^D>|S|^{1+1/(2^{k+1}n)}$ at that mark. The degrees, positions, and digit supports of the signed differences are restricted by the specified blocks. Excluding the configuration for every eligible mark for some fixed $D,k$ would give a Mahler gap. Whether this can be done remains open. [Fixed-power comparison](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#any-fixed-improvement-over-the-elementary-block-bound-would-suffice)

## A finite box estimate for different scalar directions

The following counting argument works at every prime and requires only the cardinalities of finite sets. Choose a nonempty base set $S_0$ from the main lane by deleting some sites, and finite nonempty endpoint sets $C_i$ on disjoint omitted sites. Include their lane multipliers in $C_i$, put $N=\min_i|C_i|$, and write $K_0=K|S|/|S_0|$. All the sets contributing to $S_0+\sum_i C_i$ occur on distinct sites in $A_{Dm}(x)$, whose size is at most $Y_m(x)^D$ by dividing into consecutive blocks. Averaging over that support gives a $z$ for which the function
```math
       f(c_1,\dots,c_k)=1_{S_0}(z-\textstyle\sum_i c_i)
```
has mean at least $1/K_0$ under independent uniform choices from the $C_i$.

Choose independent pairs $c_i^0,c_i^1$ uniformly from each $C_i$. The probability that $f$ equals one at all $2^k$ corners is at least $K_0^{-2^k}$. Indeed, in the average of the product over the corners, integrate over the two choices for the last coordinate. This squares the conditional mean of the product over the other corners. Jensen's inequality bounds the result below by the square of its mean. Apply the same box inequality in the remaining coordinates at each fixed last coordinate, then Jensen again. Induction starts at $k=1$ with the square of the mean.

Put $v_i=c_i^0-c_i^1$. For any prescribed coefficients $(a_0,\ldots,a_k)$ in the prime field with some $a_i\ne0$ for $i\ge1$, the event $a_0+\sum a_i v_i=0$ has probability at most $1/N$. Condition on all choices except $c_i^0$ for one such index. For any library of $L$ such affine relations, at least
```math
                              K_0^{-2^k}-L/N                            \tag{3}
```
of the choices have all corners in the translate and avoid every tested relation. Thus $L<N/K_0^{2^k}$ suffices. The lack of any independence assumption on the original directions allows the omitted blocks to come from different residue classes.

## The short-prefix parameters

Here $m=\lfloor(\log_2p)/2\rfloor$, the order of $y$ exceeds $p^{1/3}$ and $Y_{\lfloor\sqrt m\rfloor}(y)\le\exp(0.20\lfloor\sqrt m\rfloor)$. For fixed $D,k$ the statements hold at every sufficiently large prime satisfying these tests. The common native model gives a log measure $H>0$ with
```math
         \log |S|\ge0.96 mH,\qquad
         \log Y_j(y)\le jH+o(mH)\quad(1\le j\le m).
```
The uniform upper error comes from the degree-$`O(\sqrt m)`$ embedding box and $H\gg (\log(2m))^{-3}$. In particular $\log |S|\to\infty$. These are the only arithmetic estimates needed here. [All-prime short-prefix bounds](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#a-model-valid-at-this-prime)

Delete the main interval $[s,s+r)$ to obtain $S_0$. Then $S=S_0+y^sA_r(y)$ and $|S|/|S_0|\le Y_r(y)$. Each omitted block has $N=Y_{\lfloor m/n\rfloor}(y)\ge |S|^{1/n}/2$ endpoints, by chopping $S$ into $n$ consecutive blocks and at most $n-1$ spare digits.

Take all coefficient tuples from $(A_\ell(y)-A_\ell(y))^{k+1}$, multiplying the constant coordinate by $y^s$. Omit tuples whose last $k$ entries are zero. Avoiding this set of at most $Y_\ell(y)^{2(k+1)}$ affine relations forces (2). Also test all nonzero homogeneous integer tuples with coefficients of absolute value at most $B=\lfloor |S|^{1/(16kn)}\rfloor$. These remain nonzero in the prime field since $B<p$. The combined library has size at most
```math
                 L\le Y_\ell(y)^{2(k+1)}+(2B+1)^k .
```
In units of $(\log|S|)/n$ the upper bounds for $2^k\log K$, $2^k\log Y_r$ and $\log L$ are respectively $1/2$, $1/(8\cdot0.96)+o(1)$ and $1/(4\cdot0.96)+o(1)$. Their sum is less than $0.9$ for all large primes. Therefore $K_0^{2^k} L<N$ and (3) supplies the required choices.

Their corners lie in $S_0$ with basepoint $u=z-\sum_i c_i^0$. Each corner consequently accepts every choice of the deleted main digits, giving (1). The set of corners is also a translate of corner choices in the omitted sum, by taking the opposite choice on every block. Since $r\le\ell$ and $`\{0,1\}\subset A_\ell(y)`$, (2) proves disjointness in (1). This completes the finite implication.

## A proper digit progression with the same alphabet in every position

At the same prime marks, fix $D\ge2$ and suppose $K\le |S|^\epsilon$ with $0\le\epsilon\le1/2$ and $(D-1)\epsilon<1$. Let $q$ be any positive integer with
```math
           2\le q\le\sqrt m/(\log(2m))^5,\quad
           b=\lfloor m/q\rfloor-1,\quad v=xy^b .
```
There exist $z\in\mathbb F_p$ and **one** alphabet $E\subset A_b(y)$ such that
```math
 z+E+vE+\cdots+v^{q-1}E\ \subset\ S,\qquad
 |E+vE+\cdots+v^{q-1}E|=|E|^q
              \ge |S|^{1-(D-1)\epsilon-o(1)}.                           \tag{4}
```
The error tends to zero uniformly over the primes, marks, and displayed depths $q$. For fixed $D$ it is $O_D(qd\log(2m)/\log|S|)$, where $d$ is the degree of the short-prefix model. For fixed $\epsilon$ with $(D-1)\epsilon<1$, even at depths of order $\sqrt m/(\log(2m))^5$ each of two alphabet symbols can be chosen independently at every position. This gives a translated, scaled copy of the entire proper ordinary binary cube $A_q(v)$ inside $S$. The larger alphabet captures the fraction of the logarithm of the original support in (4). The same proper progression $P=\sum_{i<q}v^iE$ has a translate of $x^jP$ contained in $S$ for every $0\le j<D$. Thus for each $a\in P$ one has $P-a\subset\bigcap_{j<D}x^{-j}(S-S)$.

Write $u$ for the native lift of $y$. The degree comparison at equal widths implies that $x$ lifts to a root $\omega$ in $\mathbb Q(u)$, because extension degree $e\ge2$ would give $D\log Y_m(x)\ge(2-o(1))\log|S|$. The width-$`m`$ partitions lift at both units and $\omega^D=u$ with $H(\omega)=H(u)/D$. [Degree and exact transfer at the marked prime](recovering-roots-in-a-number-field-from-two-ordinary-counts-at-one-prime.md#separating-a-root-in-the-field-from-a-root-in-an-extension)

For a unit $\gamma$ of degree $d$, the addition map from $A_a(\gamma)\times A_c(\gamma)$ to $A_{a+c}(\gamma)$, multiplying the second coordinate by $\gamma^a$, has each fiber of size at most $(C m)^d$ for $a+c\le m$, with an absolute $C$. Fix one pair in a fiber. Any other second coordinate differs by an algebraic integer $w$ whose modulus at a contracting or neutral conjugate is at most $c$. At an expanding conjugate the equality of the sums, followed by division by $\gamma^a$, bounds its modulus by $a$. The integral elements inside this box number at most $(Cm)^d$, from the nonzero norm of differences and coordinate cells of side $1/4$. The first coordinate is determined by the second.

Take $U=A_b(y)$ and $K_b=Y_b(x)^D/|U|$. Concatenating $q$ equal native blocks at $\omega$ and applying this fiber bound repeatedly gives $q\log Y_b(x)\le\log Y_m(x)+O(q d\log(2m))$. At $y$ partition the word into $q$ blocks and fewer than $2q$ remaining digits. Thus $q\log|U|\ge\log|S|-2q\log2$. Together these inequalities give
```math
          q\log K_b\le\log K+O_D(qd\log(2m)).                           \tag{5}
```

For every $1\le j<D$, the size of $U-x^jU$ equals that of $U+x^jU$, because $U$ is centrally symmetric. The positive sum fits in $A_{Db}(x)$, giving size at most $K_b|U|$ for both sets. Choose independent shifts $t_j$ uniformly from $U-x^jU$. Each $e\in U$ has probability $|U|/|U-x^jU|\ge1/K_b$ of satisfying $t_j+x^je\in U$. Thus one choice gives a common set $E_0\subset U$ of size at least $|U|/K_b^{D-1}$ with $t_j+x^j E_0\subset U$ simultaneously for every $j$. Take $t_0=0$. For $i=0,\ldots,q-1$, write $i=D f_i+j_i$ with $0\le j_i<D$, and assign a block of main-lane sites starting at $s_i=ib+f_i$. These blocks are disjoint and end by width $m$ because $qb+q\le m$. The identity $y^{s_i}x^{j_i}=v^i$ proves containment in (4) for $E_0$, with $z=\sum_{i<q} y^{s_i}t_{j_i}$. For the dilation by $x^j$, decompose $i+j=D f'_i+j'_i$ instead. The starts $ib+f'_i$ are still disjoint and the last block ends by $qb+q\le m$, since $0\le j<D$. This gives the simultaneous containments after translating by the corresponding sums of the $t_{j'_i}$.

Identify the symbols in $U$ with their native values in $\mathbb Q(u)$. Greedily select a subset $E\subset E_0$ such that each nonzero difference of its symbols has modulus greater than $m$ at some embedding. The same norm packing bounds the number removed per selected symbol by $(Cm)^d$. Therefore $|E|\ge |U|/(K_b^{D-1}(Cm)^d)$.

To see properness, suppose two alphabet strings have the same modular endpoint. Express each as main-lane binary blocks $y^{s_i}(t_{j_i}+x^{j_i}e_i)$ plus the same shift adjustment. The two complete binary words also coincide natively at $u$. In the individual blocks, the native difference of the two endpoints is $\omega^{j_i}(e_i-e_i')$ as well. Indeed the difference between these two descriptions at $\omega$ is an integral polynomial of width at most $Db$ with coefficient sum of absolute values at most $4b$. Its norm if nonzero is at most $(4b)^d\exp(Db H(\omega))<p$, so the identity at the prime lifts.

Let $i$ be the last differing symbol. At expanding embeddings of $u$, dividing the difference of all earlier main-lane digits by $u^{s_i}$ gives $|\sigma(\omega^{j_i}(e_i-e_i'))|\le m$. There $|\sigma(\omega)|>1$, so the same bound holds for the symbol difference. At every remaining embedding it already has modulus at most $b$ as a difference in $A_b(u)$. This contradicts the choice of $E$. Hence the displayed progression is proper. The lower size bound follows after multiplying the logarithmic alphabet estimate by $q$ and applying (5). Finally $d=O(\sqrt m)$ and $\log|S|\gg m/(\log(2m))^3$ give the asserted uniform error. This establishes (4) without an assumption on the number of expanding conjugates.
