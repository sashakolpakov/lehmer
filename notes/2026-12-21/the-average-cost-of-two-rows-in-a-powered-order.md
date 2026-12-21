# The average cost of two rows in a powered order

## How much index is visible in a pair

Let $Q$ be prime and let $\alpha$ be an algebraic unit with $\beta=\alpha^Q$ of the same degree $d$. Put

~~~math
       O=\mathbb Z[\alpha],\qquad L=\mathbb Z[\beta],\qquad
       I=\ln[O:L].
~~~

For $`0\le s<Q`$ define

~~~math
   D_s=\{v\in L:\alpha^s v\in L\},\qquad
   J_s=\ln[L:D_s]=\ln[L+\alpha^sL:L].
~~~

These quantities depend only on $s$ modulo $Q$, since $\beta$ is a unit of $L$. Write $I^{(Q)}$ for the contribution of the prime $Q$ to $I$, meaning $`v_Q([O:L])\ln Q`$. Then

~~~math
    \boxed{\displaystyle
       \frac1Q\sum_{s=0}^{Q-1} J_s
           \ge \frac{I-I^{(Q)}}4+\frac{I^{(Q)}}{11}
           \ge \frac I{11}.}                                        \tag{1}
~~~

The average includes $`J_0=0`$. Each $`J_s\le I`$. In particular when $`I>0`$, at least $Q/21$ of the pairs with row zero have $`J_s\ge I/22`$. This is uniform in the stride and in the degree. It also applies at primes dividing the discriminant, without assuming that either order is maximal.

For example, a collision with $g(\beta)=\alpha^s h(\beta)\ne0$ for integral polynomials $g,h$ implies

~~~math
      [L:D_s]\mid |N_{\mathbb Q(\beta)/\mathbb Q}(h(\beta))| .
~~~

Indeed $`D_s`$ is an ideal of $L$, so $`h(\beta)L\subset D_s`$. Thus if the denominator is a signed word of length $j$ with $b$ nonzero terms,

~~~math
         J_s\le (j-1)\ln M(\beta)+d\ln b .                            \tag{2}
~~~

We give a second application to distinct binary sums below. Both applications concern the case of one independent row in the [integer recovered by rounding two counts](rounding-the-number-of-independent-binary-rows.md#an-integer-from-two-ordinary-counts).

## From the average to one ideal

Work at a rational prime $\ell$ and write $O,L$ also for their completions. In the local proof all lengths are logs of finite cardinalities to base $\ell$. Denote the local contributions to $`I,J_s`$ in these units by $`i,j_s`$. We use the following criterion. Suppose that for every ideal $A$ of finite index in $O$, writing

~~~math
            a=\mathop{\mathrm{length}}(O/A),\qquad
            b=\mathop{\mathrm{length}}((L+A)/A),
~~~

we have

~~~math
                    b\ge a/2-\kappa i.                               \tag{3}
~~~

Then the mean of the $`j_s`$ is at least $(1/2-\kappa)i$.

Indeed fix an ideal $C=\ell^N O\subseteq L$, and use bars for images in $G=O/C$. On its additive subgroups $W$ consider

~~~math
        F(W)=\frac1Q\sum_{s=0}^{Q-1}
               \mathop{\mathrm{length}}(W\cap\alpha^s\bar L)
                       -\tfrac12\mathop{\mathrm{length}}(W).
~~~

This is supermodular under sum and intersection. For each fixed subgroup $U$, the sum of two intersections with $U$ lies in the intersection of the sum with $U$, while the length function itself is modular. Therefore the sum of two maximizers is again a maximizer. The largest maximizer is invariant under multiplication by $\alpha$, since that action permutes the summands of $F$. Its preimage is an ideal $A$ of $O$, because $\alpha$ generates $O$ over $`\mathbb Z_\ell`$.

Write $`l=\mathop{\mathrm{length}}(\bar L)`$. Then

~~~math
      F(\bar L)=l/2-\frac1Q\sum_s j_s,\qquad
      F(\bar A)=l/2-i/2+a/2-b .
~~~

Here invariance of $A$ makes all the intersection lengths equal to $l-b$ at $\bar A$. Comparing proves the criterion. In general the elementary lower bound on the mean is $i/Q$. Indeed for each nonzero $s$ modulo $Q$ the sum of $\alpha^{ks}L$ for $`0\le k<Q`$ equals $O$. Adding each of the last $Q-1$ terms costs at most $`j_s`$ in log index, by comparison with the preceding term. This proves (1) locally at $\ell=Q$ if $Q\le11$.

## Projecting to clusters of conjugates

Extend scalars to the integer ring $R$ of a finite splitting field over $`\mathbb Q_\ell`$. Use its valuation $v$ with $v(\ell)=1$. Normalize lengths over $R$ by dividing the module length by the ramification index. This preserves the preceding lengths under extension of scalars, by diagonalizing the lattice inclusions. Let $`\alpha_j`$ and $`\beta_j=\alpha_j^Q`$ be the corresponding distinct conjugates.

For a group $S$ of conjugates, let $`O_S,L_S,A_S`$ be the projections of the extended modules to its coordinates. Thus $`O_S`$ is the image of $`R[X]`$ under evaluation at the $`\alpha_j`$ for $j\in S$, and likewise for $`L_S`$ at the $`\beta_j`$. In particular $`A_S`$ is an ideal of $`O_S`$. For any two distinct indices put

~~~math
      u_{jk}=v(\alpha_j-\alpha_k),\qquad
      w_{jk}=v(\beta_j-\beta_k),\qquad w_{jk}\ge u_{jk}.
~~~

The Vandermonde determinants give

~~~math
       i=\sum_{j\lt k}(w_{jk}-u_{jk}),\qquad
       i_S=\mathop{\mathrm{length}}(O_S/L_S)
                         =\sum_{j\lt k\text{ in }S}(w_{jk}-u_{jk}).
~~~

For a partition into clusters $S$, put $`a_S=\mathop{\mathrm{length}}(O_S/A_S)`$ and $`b_S=\mathop{\mathrm{length}}((L_S+A_S)/A_S)`$. We need two facts,

~~~math
 \begin{aligned}
        a&\le\sum_S a_S,
        \\ b&\ge\sum_{S\in\mathcal T} b_S
             -\sum_{\{S,T\}\subset\mathcal T}
                           \sum_{j\in S,\ k\in T} w_{jk}
                    \quad\text{for every collection }\mathcal T .
 \end{aligned}                                                       \tag{4}
~~~

For the first, split any group of conjugates into two parts $S,T$. Projection of $`A_{S\cup T}`$ onto $`A_T`$ is surjective. Its kernel, viewed in $`A_S`$, contains $`g A_S`$ where $`g=\prod_{k\in T}(X-\alpha_k)`$ acts by evaluation on $S$. Indeed multiplication by $g$ preserves the ideal and kills the coordinates of $T$. Thus the length lost from $`A_S\oplus A_T`$ to $`A_{S\cup T}`$ is at most $`\sum_{j\in S,k\in T}u_{jk}`$ by the multiplication determinant. This is exactly the length lost from $`O_S\oplus O_T`$ to $`O_{S\cup T}`$ by Vandermonde. Subtract and iterate. For the second, project $L$ onto the chosen clusters, then reduce modulo their $`A_S`$. The image has length at most $b$. Relative to the independent images from the $`L_S`$ the length lost is at most the index length of the projected order in their product, which is the displayed sum of $`w_{jk}`$ by Vandermonde.

### Residue characteristic different from the stride

For $\ell\ne Q$ group the conjugates by equality of their residues. Within each cluster $`w_{jk}=u_{jk}`$ by the nonzero derivative of the power map at the common residue. Hence $`L_S=O_S`$ and $`b_S=a_S`$. Between different clusters $`u_{jk}=0`$. Choose each cluster independently with probability $1/2$ in (4). The expected sum of the $`b_S`$ is at least $a/2$ and the expected loss is $i/4$. This gives (3) with $\kappa=1/4$.

### Residue characteristic equal to the stride

Suppose $\ell=Q\ge13$. Group indices by $`u_{jk}>1/(Q-1)`$, an equivalence relation by the valuation inequality. Within a cluster $`w_{jk}=1+u_{jk}`$, by the first term of the binomial expansion. Between clusters $`w_{jk}\ge Q u_{jk}`$ by the same expansion, including at equality of the two possible leading valuations. Write

~~~math
    i_{\rm in}=\sum_S i_S=\sum_S\binom{|S|}{2},
          \qquad i_{\rm out}=i-i_{\rm in}.
~~~

We show within each cluster that for every $`0\le v_0\le1`$,

~~~math
                      b_S\ge v_0 a_S-v_0^2 i_S .                    \tag{5}
~~~

Fix a cluster of size $r$ and a root $c$ in it. In $`O_S`$ use $t=X-c$ as the variable, with the monic relation $`\prod_{j\in S}(t-(\alpha_j-c))=0`$. Choose an irrational $`\omega>1/(Q-1)`$ smaller than every finite $`v(\alpha_j-c)`$ in this cluster. The weight of a nonzero term $`a_j t^j`$ is $`v(a_j)+j\omega`$. In the unique remainder of degree less than $r$, a nonzero polynomial has a unique term of least weight. Reducing any term of degree at least $r$ strictly increases its weight, by the coefficient bounds from the relation.

For $`0\le j<r`$ let $`c_j`$ be the least valuation of the coefficient of $t^j$ among elements of $`A_S`$ whose least weight term occurs at $j$. These minima exist since the ideal contains a scalar multiple of the whole order. Then

~~~math
            c_0\ge c_1\ge\cdots\ge c_{r-1},\qquad
                         a_S=\sum_{j=0}^{r-1} c_j .
~~~

Multiplying by $t$ proves monotonicity for $`j<r-1`$. For the sum, choose one minimizing element for each $j$. In their coefficient determinant the diagonal product uniquely minimizes valuation, since the sum of the column weights is the same for every permutation. These elements generate $`A_S`$ over $R$. In fact one can cancel the least weight term of any member of the ideal by an integral multiple of the corresponding chosen element. Each cancellation increases the least weight. There are only finitely many weights below any fixed bound in these $r$ positions, so any infinite process converges in the complete lattice and the span of the chosen elements is closed. Their determinant gives the stated length.

The element $u=(c+t)^Q-c^Q$ belongs to $`L_S`$. Its least weight term before reduction is $Qc^{Q-1}t$, by the choice of $\omega$. Therefore $u^j$ for $`0\le j<r`$ has least weight term at $j$ with coefficient valuation $j$, also after reduction. In linear combinations of the $u^j$ take coefficients in a set of representatives modulo valuation $`(c_j-j)_+`$ at position $j$, meaning modulo the ideal of elements of at least that valuation. Distinct choices give distinct images modulo $`A_S`$. In their difference the least weight comes from one of the terms at a position $j$ with coefficient valuation strictly less than $`c_j`$, impossible in $`A_S`$. Hence

~~~math
               b_S\ge\sum_j(c_j-j)_+
                    \ge\frac{k}{r}a_S-\binom{k}{2}
                         \qquad(0\le k\le r).
~~~

The second inequality uses the first $k$ terms and monotonicity of $`c_j`$. Average over $k$ binomial with parameters $`r,v_0`$ to prove (5).

In (4) choose clusters independently with probability $`p_0=11/18`$, and use $`v_0=1/(2p_0)`$ in (5). This gives

~~~math
     b\ge a/2-\frac{1}{4p_0}i_{\rm in}
                   -p_0^2\frac{Q}{Q-1} i_{\rm out}
        \ge a/2-\frac9{22} i .
~~~

Indeed $`1/(4p_0)=9/22`$ and $`(11/18)^2(13/12)<9/22`$. The criterion gives a mean of at least $i/11$. Summing the local inequalities with weights $\ln\ell$ proves (1).

## Two ordinary binary rows

Let $B$ be the binary sums of the first $m$ powers of $\beta$, beginning with one. Write $`\sigma=(\ln|B|)/m`$ and let $E$ be the exponent of the finite additive group $O/L$, using $E=1$ for a trivial group. Put

~~~math
         \psi_E(M)=
       \begin{cases}
            1,& E=1,
            \\ \min(1,\ln(M+1)/\ln E),& E>1.
       \end{cases}
~~~

For every integer $M\ge1$ with $\tau=M\sigma\le1/64$ we have

~~~math
  \boxed{\displaystyle
    \frac1Q\sum_{s=0}^{Q-1}
           \ln\frac{|B+\alpha^s B|}{|B|}
       \ge d\ln2+\psi_E(M)
                      \left(\frac{I-I^{(Q)}}4+\frac{I^{(Q)}}{11}\right)
                    -d\tau(9+2\ln(1/\tau)).}                         \tag{6}
~~~

In particular if $E\sigma\to0$, taking $M=E$ charges the entire index with the weights in (1), at a cost $o(d)$.

Here are the details of the binary deduction. For two rows use the two lattices $`\Lambda_0=L`$ and $`\Lambda_s=\alpha^s L`$, retaining two copies also when $s=0$. For a list of positive invariant factors $`h_i`$ of a finite additive group $G$, put $`J(G,M)=\sum_i\ln\min(M+1,h_i)`$. Define

~~~math
     G_{s}=\Lambda_s/(\Lambda_s\cap\Lambda_0)\simeq L/D_s .
~~~

This embeds into $O/L$ by projection, so $`J(G_s,M)\ge\psi_E(M)J_s`$. Reversing the roles of the lattices gives $`G_{-s}`$ after scaling. The two groups have the same size since the two lattices have the same covolume.

Use the [reservation and residue estimates (2)–(4)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#the-residue-count-at-a-finite-width), now placing the extra block from each row in the other row's sum. Put $k=\lceil M(1+\ln(1/\tau))\rceil$, $b=(k+1)d+1$ and $N=\lfloor m/b\rfloor$. Since $`\ln |B|\ge d\ln2`$ under the rate hypothesis, the estimates there give $`b/m<1/2`$. Indeed $`m<d`$ would have rate $\ln2$ by independence of the first $m$ powers. There is one block of $b$ consecutive sites such that each row outside it has a set $`X_i`$ of at least $`|B|^{1-1/N}`$ values, by the entropy deletion argument there and scaling.

Use the first $d$ reserved positions on each row for the basis cube $`C_i`$ of $`\Lambda_i`$. Let $`E_i`$ consist of the sums on the next $kd$ positions of that row. In the quotient by the other lattice, every block of $d$ positions generates the row image as a group, since $\beta$ is a unit in $L$. The [repeated list estimate (3)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) shows that the numbers $`R_s,R_0`$ of cosets occupied by these two extra blocks satisfy

~~~math
         \ln R_s\ge J(G_s,M)-d e^{1-k/M},\qquad
         \ln R_0\ge J(G_{-s},M)-d e^{1-k/M}.
~~~

Apply the [coset sum inequality (4)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#adding-a-row-while-counting-occupied-cosets) first with $`E_s+C_0+X_0`$ and then adding $`E_0+C_s+X_s`$. The result is

~~~math
       |B+\alpha^sB|^{1/d}
          \ge |B|^{(1-1/N)/d}\left(R_s^{1/d}+R_0^{1/d}\right).
~~~

Taking logs, using $`\ln|B|/N\le 2d\tau(4+\ln(1/\tau))`$ and $e^{1-k/M}\le\tau$, proves the individual bound with $`\psi_E(M)J_s`$ as the index term. Averaging gives (6).

For the [prime cycle of (1)–(2) in the rounding theorem](rounding-the-number-of-independent-binary-rows.md#an-integer-from-two-ordinary-counts), suppose the rounded integer is one. For every sufficiently large input the common unit lift satisfies all the algebraic hypotheses above. Both (2) for signed collision witnesses of length $j\le m$ and (6) for ordinary rows transfer to this prime. Indeed all binary partitions for distinct row indices agree with their lifts. For $s=0$ a difference of two doubled-row sums has coefficient norm at most $2m$ and degree at most $m-1$ in $\beta$. Its nonzero norm has logarithm at most $`m\ln M(\beta)+d\ln(2m)<\ln p`$ by the [common lift bounds (5)–(6)](rounding-the-number-of-independent-binary-rows.md#a-common-field-and-exact-reduction-for-the-full-word). Thus this count transfers too. The rate hypothesis in (6) is separate. At $M=1$ it holds automatically for large inputs by concatenating the length $\lfloor\sqrt m\rfloor$ blocks of the prefix hypothesis.

## Recovering almost all the index with a bounded number of rows

Start with row zero. Append $k$ further labels chosen uniformly without replacement from $1,\ldots,Q-1$, where $`0\le k<Q`$. Write $S$ for the resulting set including zero and put

~~~math
     W_S=\sum_{s\in S}\alpha^s L,\qquad
     R_k=\frac{I-I^{(Q)}}{1+k/4}
                    +\frac{I^{(Q)}}{(1+3k/128)^{1/3}} .
~~~

Then

~~~math
             \boxed{\displaystyle
                \mathbb E\ln[O:W_S]\le R_k.}                         \tag{7}
~~~

Thus for every $`0<\epsilon<1`$ one can recover at least $(1-\epsilon)I$ of the log index with $O(\epsilon^{-3})$ rows, uniformly in $Q,d$. If the number exceeds $Q$, simply use all rows.

For the proof return to the local lengths at $\ell$. For $`0<\theta\le1`$ the cluster estimates give, for every ideal $A$ as in (3),

~~~math
      b\ge\theta a-\kappa_\theta i,\qquad
      \kappa_\theta=
      \begin{cases}
          \theta^2,&\ell\ne Q,
          \\ 2\theta^{4/3},&\ell=Q.
      \end{cases}                                                     \tag{8}
~~~

Indeed for $\ell\ne Q$ select clusters with probability $\theta$. For $\ell=Q$ use selection probability $\theta^{2/3}$ and $`v_0=\theta^{1/3}`$ in (5), recalling $Q/(Q-1)\le 2$. The cluster argument proving (5) applies also at $`Q<13`$, since only the numerical choice after (5) used the larger prime.

Let $W$ be any additive intermediate lattice between $L$ and $O$, of colength $a$. Use the same functional $F$ as before, replacing the coefficient $1/2$ of the length of the subgroup by $1-\theta$. The new functional again achieves its maximum at the image of an ideal. At $\bar W$ it equals

~~~math
      l-(1-\theta)(l+i)+\theta a
             -\frac1Q\sum_{s=0}^{Q-1}
                   \mathop{\mathrm{length}}((W+\alpha^s L)/W).
~~~

At the maximizing ideal, (8) bounds the last two terms together by $`\kappa_\theta i`$. Thus the mean gain in length is at least $`\theta a-\kappa_\theta i`$. If $W$ is the sum of the rows chosen so far, the mean over the remaining labels is at least this much since every used label gives zero gain.

If $i=0$ there is nothing to prove. Otherwise put $`u=a/i\in[0,1]`$. For $`u>0`$ take $\theta=u/2$ at $\ell\ne Q$ and $\theta=(u/4)^3$ at $\ell=Q$. The conditional expected decrease in $u$ is at least $u^2/4$ or $u^4/128$, respectively. These bounds hold also for $u=0$. By Jensen the successive expectations $`z_k`$ therefore satisfy $`z_0=1`$ and

~~~math
       z_{k+1}\le z_k-c z_k^{1+b},
       \qquad (c,b)=(1/4,1)\quad\text{or}\quad(1/128,3).
~~~

While positive, the inverse powers $`z_k^{-b}`$ increase by at least $bc$ at each step since $(1-v)^{-b}\ge1+bv$. Once zero the expectations stay zero. Adding the resulting bounds with weights $i\ln\ell$ proves (7).

## A finite binary consequence without reserving any positions

Let $B$ again be the length $m$ binary row at $\beta$. Put $n=\lfloor m/d\rfloor\ge1$ and take any integer $1\le M\le n$, without the rate restriction of (6). For the random set of labels just used,

~~~math
 \boxed{\displaystyle
      \mathbb E\ln\frac{|\sum_{s\in S}\alpha^s B|}{|B|}
           \ge \psi_E(M)(I-R_k)-kd e^{1-n/M}.}                      \tag{9}
~~~

In fact the stronger lower bound for any fixed list of rows in this experiment is

~~~math
      \ln\frac{|\sum_{s\in S}\alpha^s B|}{|B|}
             \ge J(W_S/L,M)-kd e^{1-n/M}.                           \tag{10}
~~~

To see this, let $W$ be the sum of the previous row lattices, starting with $L$. The new row with label $s$ supplies $n$ disjoint lists of $d$ elements each generating $G=(W+\alpha^s L)/W$ in the quotient. The repeated list estimate used in (6) gives at least $\exp(J(G,M)-d e^{1-n/M})$ occupied cosets. Representatives of different cosets give disjoint translates of the preceding binary sum, since that sum lies in $W$.

The truncated quantity $J$ is subadditive under extensions of finite abelian groups. Indeed let $`m_j(G)`$ be the largest size of a subgroup generated by at most $j$ elements. This is the product of the largest $j$ invariant factors, padding by ones, as in the [invariant factor comparison (5)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group). Hence

~~~math
       \ln|G|-J(G,M)=\max_{j\ge0}
                         (\ln m_j(G)-j\ln(M+1)).
~~~

For $H\subseteq G$, lifting generators from $G/H$ and adjoining generators in $H$ gives $`m_{j+l}(G)\ge m_j(H)m_l(G/H)`$. This proves the claimed subadditivity. Apply it along the successive row additions to obtain (10). Since $`W_S/L`$ is a subgroup of $O/L$, its truncated quantity is at least $`\psi_E(M)\ln[W_S:L]`$. Averaging and using (7) proves (9).

In the prime cycle with rounded integer one, (9) and (10) transfer exactly by the binary partition theorem. We can take $M=\lfloor n/(3\ln m)\rfloor$ since $`d<\sqrt m`$ and $Q\ll (\ln m)^3$. The additive error is then $o(1)$ uniformly for $`k<Q`$. In particular the factor $`\psi_E(M)`$ is one whenever $E\le1+\lfloor n/(3\ln m)\rfloor$. This version charges a larger part of the index when the exponent grows, at the expense of the separate $d\ln2$ term in (6).

The bound concerns the cost of a perfect root within its own power field. It leaves open whether the powered index must be large and whether one can exclude a single independent row.
