# Dyadic saturation of relations at degree records

Many multipliers with **identical binary collision partitions** can acquire independently prescribed growth rates under a single automorphism of the multiplicative group of a prime field. Their individual orders stay unchanged. The arithmetic step bounds the loss of independence on adjoining all dyadic radicals of the conjugates.

## The setting

Take a strict degree record $\beta$. This means $H=\ln M(\beta)$ is the minimum positive log Mahler measure of an algebraic unit through degree $d=[\mathbb Q(\beta):\mathbb Q]$, with no smaller degree attaining it. Assume $H$ sufficiently small. We use the [block and sign alternatives at strict records](coefficient-relations-beyond-one-expanding-pair.md#why-these-cases-suffice-at-strict-degree-records).

Every positive power preserves the degree. The $d=2r$ conjugates are inverse pairs, with one chosen root $\gamma_i$ per pair. The $r=bt$ pairs split into $t$ blocks of size $b\ge7$. The splitting group contains the ordinary alternating permutations within each block, independently in the chosen orientations. In the coherent case the preimage of the product of these alternating groups has constant signs within each block, so the signs give a homomorphism to an abelian group. Its commutator subgroup acts with positive signs and still projects onto the product by perfectness. There are two cases.

* **Independent signs.** Within each block the group contains all even sets of inversions, acting trivially elsewhere.
* **Coherent signs.** The group sends each chosen half of a block to a chosen half or its inverse. On each block $B$ the product $\xi_B=\prod_{i\in B}\gamma_i$ is a root of unity.

Write $E_i=\mathbb Q(\gamma_i)$, let $K$ be the splitting field and put $F=K(\mu_\infty)$, adjoining all roots of unity. We use primitivity in $E_i$. For $u\in E_i$ and integers $e>0,h$,

~~~math
          u^e/\gamma_i^h\in\mu_\infty\quad\Longrightarrow\quad e\mid h.
                                                                        \tag{1}
~~~

Otherwise divide the exponents by their gcd, working modulo torsion, and use Bézout to express $\gamma_i$ as a proper power times torsion in $E_i$. Its base is an algebraic unit. By scaling of absolute logarithmic height and degree at most $d$, this gives a smaller positive log measure in degree at most $d$.

## Relations modulo powers

Put $c=4$ in the independent case and $c=2^{\nu_2(b)}$ in the coherent case. For every power of two $M$ divisible by $c$ we have

~~~math
 \boxed{\displaystyle
  \prod_i\gamma_i^{v_i}\in F^{\times M}
  \quad\Longrightarrow\quad
  \begin{cases}
    v_i\equiv0\pmod{M/c} &\text{in the independent case},
    \\ v_i\equiv v_j\pmod{M/c}\ \text{within each block}
                         &\text{in the coherent case}.
  \end{cases}}                                                       \tag{2}
~~~

We view the ordinary alternating actions, and the even inversions when present, as automorphisms of $F$ fixing $\mu_\infty$. Indeed the alternating actions are perfect. The pair inversions also have trivial image in every abelian quotient, since they are conjugate within a block and the product of the inversions on $`\{i,j\}`$ and $`\{j,k\}`$ is the inversion on $`\{i,k\}`$. Thus these actions fix $K\cap\mathbb Q(\mu_\infty)$ and extend with identity on $\mathbb Q(\mu_\infty)$.

### Independent signs

Suppose $\omega^4=\gamma_i^u\gamma_j^v$ in $F$ for two indices in one block. We show $u$ is even. Let $s$ invert $i,k$ with $k$ a third index in that block. The alternating permutations and even inversions away from $i,j$ within the block fix $\omega$. On this subgroup the action on $\omega$ is through a character into $\mu_4$, which is trivial by the same perfectness and pair argument since $b-2\ge5$.

For any $`g\in\mathop{\mathrm{Gal}}(F/E_i E_j)`$, the commutator $C=gsg^{-1}s^{-1}$ is the flip on $k,gk$, or the identity if the underlying labels coincide. Indeed this holds on $K$ and the commutator fixes all roots of unity. Thus $C$ fixes $\omega$ and commutes with $s$. Since $g\omega/\omega\in\mu_4$, it also fixes $g\omega$. Hence $gs\omega=Csg\omega=sg\omega$. The ratio $g\omega/\omega$ is fixed by $s$, so

~~~math
                 w=\omega/(s\omega)\in E_i E_j,\qquad
                 w^2=\pm\gamma_i^u .
~~~

In fact $w\in E_i$. The action of the stabilizer of $\gamma_i$ on $w$ is through a quadratic character. It is trivial on the alternating permutations and even inversions on the remaining labels of the block. These act transitively on the other individual roots in the block, including their inverses. Each element fixing $\gamma_i$ can therefore be corrected by one of them to fix $\gamma_j$ as well. Such elements fix $w$ by the preceding descent. Now (1) proves the claim.

Apply a pair inversion on $i,j$ to the relation in (2) and divide. We obtain $(\gamma_i^{v_i}\gamma_j^{v_j})^2\in F^{\times M}$, so the product inside the square belongs to $F^{\times(M/2)}$. Here one can discard arbitrary torsion factors since $F$ contains all roots of unity. If $M/2\ge4$ the fourth-power argument makes both exponents even. Divide them and the power by two and repeat down to power two. This gives divisibility by $M/4$.

### Coherent signs

We first prove that if $(\gamma_i/\gamma_j)^{1/e}\in F$ for two different labels in the same oriented block, then $e\mid b$. Choose such roots $r_{ij}$ equivariantly for ordered distinct pairs under the alternating group of this block. This is possible because the stabilizer $A_{b-2}$ acts on the choices by a character into $\mu_e$, hence trivially. On ordered distinct triples the quantity $r_{ij}r_{jk}/r_{ik}$ is a common root of unity by transitivity. Divide all $r_{ij}$ by that common value to get

~~~math
                         r_{ij}r_{jk}=r_{ik}.
~~~

This extends to repeated labels by taking $r_{ii}=1$, since the identities on distinct triples imply $r_{ij}r_{ji}=1$.

The whole stabilizer of the oriented half acts equivariantly on this family. Indeed it normalizes the alternating action, so for any element $g$ of the stabilizer the ratios $g(r_{ij})/r_{gi,gj}$ are roots of unity constant on ordered distinct pairs. The triple identity forces this constant to be one.

Take $u_i=\sum_{j\in B} r_{ij}\gamma_j^h$ for an integer $0\le h<b$ giving a nonzero sum for one $i$, possible by Vandermonde. Then $u_i/u_j=r_{ij}$ and all are nonzero. The $u_i$ are equivariant under the half stabilizer, so $u_i\in E_i$ since fixing $\gamma_i$ fixes its oriented half as a set. Also $N=\prod_{j\in B}u_j$ belongs to $E_i$. We get

~~~math
                (u_i^b/N)^e=\gamma_i^b/\xi_B .
~~~

Thus (1) implies $e\mid b$.

Return to the relation in (2). Divide by its translate by a three-cycle $`(i\,j\,k)`$ to obtain a relation supported on that triple, with exponent $v_j-v_i$ at $j$. Divide once more by the translate by a three-cycle moving $j$ to a fresh label $l$ while fixing $i,k$. Then $(\gamma_j/\gamma_l)^{v_j-v_i}$ is an $M$-th power in $F$. By Bézout and divisibility of torsion in $F$, the ratio has an $e$-th root in $F$ for $e=M/\gcd(M,v_j-v_i)$. Since $e\mid b$, this proves (2).

## Dyadic choices in the splitting field

Let $Q$ be a power of two and take $M=cQ$. Choose an arbitrary list of $Q$-th roots of unity $\epsilon_i$. In the coherent case impose $\prod_{i\in B}\epsilon_i=1$ on each block, leaving all but one position per block free. There is an automorphism fixing $F$ with

~~~math
                 \gamma_i^{1/M}\longmapsto
                         \epsilon_i\gamma_i^{1/M}\quad\text{for all }i .
                                                                        \tag{3}
~~~

Indeed the Galois group over $F$ embeds in $\mu_M^r$ by its multipliers on the radicals. Its annihilator is $`\{v\bmod M:\prod_i\gamma_i^{v_i}\in F^{\times M}\}`$, since a product of radicals is fixed exactly when its $M$-th power belongs to $F^{\times M}$. By (2) the displayed choices are trivial on that annihilator. Finite abelian duality proves (3).

In particular, starting at any dyadic level $M$ divisible by $c$, the next doubling of the radical order has relative degree exactly $2^r$ in the independent case and $2^{r-t}$ in the coherent case over $F$. Indeed (3) at level $2M$ supplies every allowed choice of signs, and in the coherent case one radical per block is redundant since the product is torsion.

## One multiplicative automorphism and many binary growth rates

Put $u_0=(\ln2)/68$ and take $m$ the largest power of two with $mH\le u_0$. Thus $u_0/2<mH\le u_0$ and $m\ge2$ for the sufficiently small $H$ under consideration. For $x\in\mathbb F_p^\times$ write

~~~math
                  A_v(x)=\left\{\sum_{j=0}^{v-1} b_jx^j:
                                                b_j\in\{0,1\}\right\}.
~~~

For each freely chosen label prescribe **any** power of two $f_i\le m$. There is a common power of two $M\le4ctm$ and a positive-density set of primes $p\equiv1\bmod 2M$ with reductions $\gamma_i\mapsto x_i\in\mathbb F_p$ having the following properties. Put

~~~math
 n=\lceil\log_2 p\rceil,\qquad L=(p-1)/M,\qquad
 v_*=\left\lfloor\frac{\ln p-3dm\ln\ln p}{mH}\right\rfloor .
~~~

The $x_i$ have identical binary equality partitions through length $`v_*`$, which exceeds $n$ for large $p$. Their orders exceed $`v_*`$. The map $x\mapsto x^{1+L}$ preserves every multiplicative order, since $L$ is even and $\gcd(1+L,ML)=1$. Simultaneously for $v=n$ and $`v=v_*`$,

~~~math
 \boxed{\displaystyle
   \ln|A_v(x_i)|=vH+O_\beta(\ln v),\qquad
   \ln|A_v(x_i^{1+L})|=vf_i H+O_\beta(\ln v).}                       \tag{4}
~~~

In particular at length $`v_*`$ the new support has size $p^{f_i/m+o(1)}$. At the ordinary length $n$, the choice $f_i=m$ gives at least $p^{1/136}$ distinct sums.

### Realizing the prescribed relative degrees

For primitive $Q$-th roots of unity $\zeta_Q$, the degrees

~~~math
       [E_i(\zeta_Q):E_i]=
       \frac{\varphi(Q)}{[E_i\cap\mathbb Q(\zeta_Q):\mathbb Q]}
~~~

are the same for all $i$ by conjugacy. The formula uses normality of the cyclotomic extension. The intersection has degree at most $2t$ because the alternating group of the block fixes this intersection and gives at least $b$ embeddings of $E_i$ over it. As $Q$ doubles from one, the relative degrees stay fixed or double. Take the first $Q$ where the relative degree is $m$. Then $Q\le4tm$, since at the previous step the relative degree was $m/2$. Take $\epsilon_i\in\mu_Q$ with $[E_i(\epsilon_i):E_i]=f_i$, possible because every intervening power of two occurs. In the coherent case complete the choices by imposing the block products, defining $f_i$ on the remaining labels by the actual relative degrees.

Use (3) with $M=cQ$ and restrict to the finite Galois extension

~~~math
                K(\mu_{2M},\gamma_1^{1/M},\ldots,\gamma_r^{1/M})
                      \quad\text{over }\mathbb Q .
~~~

By the [Chebotarev density theorem, Theorem 28.9 and Remark 28.12](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6), a positive proportion of primes admit a prime above them with this Frobenius. These primes split in $K(\mu_{2M})$. Reducing at that prime gives $x_i^L=\overline{\epsilon_i}$ by applying Frobenius to $\gamma_i^{1/M}$, where the bar denotes reduction. Hence $x_i^{1+L}$ reduces $\gamma_i\epsilon_i$.

The $Q$-th power of $\gamma_i\epsilon_i$ already generates $E_i$ by power stability. The generated field therefore contains both $\gamma_i$ and $\epsilon_i$, and

~~~math
   \mathbb Q(\gamma_i\epsilon_i)=E_i(\epsilon_i),\qquad
   [\mathbb Q(\gamma_i\epsilon_i):\mathbb Q]=df_i,\qquad
   \ln M(\gamma_i\epsilon_i)=f_i H .
~~~

The last equality uses invariance of absolute logarithmic height under torsion twists.

### Counting ordinary sums

For either unit the log number of algebraic binary readings of length $v$ lies between $v f H$ and $v f H+df\ln(1+2v)$ with $f=1$ or $f=f_i$. Use the [binary lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power), since $fH\le u_0$, and the [embedding upper bound](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#realizing-the-bound). The log absolute norm of every nonzero binary difference through length $`v_*`$ is at most

~~~math
                       df\ln v_* + v_* f H <\ln p
~~~

for large $p$ with the record fixed. Therefore all equality partitions survive reduction, proving (4). Before twisting, the partitions are identical by conjugacy. The same bound on the norms of $\gamma_i^j-1$ through $`j=v_*`$ gives the order assertion.

There is a second realization on the original multipliers. At the $m$ blocks of length $`v_*`$ starting at $0,L,\ldots,(m-1)L$ the support also has size $p^{f_i/m+o(1)}$. Indeed it is the reduction of the sums $\sum_{j<m}\epsilon_i^j F_j(\gamma_i)$ with independent binary words. Their equality partitions survive by the same norm estimate with $`\ln(mv_*)`$ in place of $`\ln v_*`$. The first $f_i$ blocks add injectively as tuples of values by independence over $E_i$, giving the lower bound. For the upper bound all embeddings have size at most $`mv_*\max(1,|\sigma\gamma_i|)^{v_*}`$. Packing using separation by the nonzero integer norm gives log size at most $`v_* f_i H+df_i\ln(1+2mv_*)`$.

If a uniform gap fails, take strict records with $H\to0$ and then sufficiently large primes for each record. The same multiplicative automorphism can keep the ordinary support at $p^{o(1)}$ on one selected multiplier and increase it to at least $p^{1/136}$ on another, although their original binary partitions agree. The construction allows these choices independently on at least $r-t$ labels. It gives no uniform lower bound on the original supports. The exponent $1+L$ grows with the prime, so this separation does not settle the [fixed-stride growth problem](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#the-finite-experiment).
