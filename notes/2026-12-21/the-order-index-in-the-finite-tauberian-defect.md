# The order index in the finite Tauberian defect

## A lower bound after cancellation of the endpoint

At an $m$-bit prime $p$ take $`z\in\mathbb F_p^\times`$, an integer $2\le b\le m/2$ and $y=z^b$ of order at least $m$. Use the [finite Tauberian test](an-integer-denominator-for-a-small-abel-average-at-double-length.md#the-remaining-divergence-question),

~~~math
 \begin{aligned}
 B&=\sum_{a=0}^{m-1}\{0,y^a\},\qquad S=\ln|B|,\qquad
         f_j=\ln\frac{|B+z^jB|}{|B|},\qquad r=1-1/m,
 \\ F&=\frac{\sum_{j=1}^m r^{j-1}f_j}{\sum_{j=1}^m j r^{j-1}},\qquad
                D_b=bmF-f_{bm}.
 \end{aligned}
~~~

The last coefficient is exactly the log growth from length $m$ to $2m$ at $y$. Write $s=S/m$, $L=\ln(1/s)$, $\eta=(\ln L)/L$ and suppose $s\le\rho$ for a sufficiently small fixed absolute $\rho>0$.

For a finite abelian group $G$ with invariant factors $h$ put

~~~math
                  J_L(G)=\sum_h\min\{\ln h,L\}.
~~~

**Theorem.** For all sufficiently large $m$, outside at most $\exp((15\rho+o(1))m)$ primes, the following holds simultaneously at all these inputs. There are nontorsion algebraic units $\beta,\gamma$ lifting $y,z$ at one prime above $p$, with $\gamma^b=\beta$. All the displayed counts agree with the counts at these units. With an absolute constant $C$ the following alternatives hold.

* If $\gamma\notin\mathbb Q(\beta)$, then $`(1+Cb/m)D_b\ge bS/2`$.
* Otherwise put $O=\mathbb Z[\gamma]$, $A=\mathbb Z[\beta]$, $I=\ln[O:A]$ and $`G_i=(A+\gamma^i A)/A`$. Then

~~~math
 \boxed{\displaystyle
  (1+Cb/m)D_b\ \ge\ (1-O(\eta))\sum_{i=0}^{b-1}J_L(G_i)
   \ \ge\ (1-O(\eta))\max\left\{
      J_L(O/A),\ \frac{27b}{512}\min\{I,L\}\right\}.}                 \tag{1}
~~~

These are bounds on the defect itself. In particular there is no error proportional to $S$ or to $bmF$. The same alternatives hold without prime deletions when starting with the units and computing the counts directly in characteristic zero.

For fixed $b$, on a sequence with $s\to0$ and bounded $`D_b`$, one must eventually have $\mathbb Q(\gamma)=\mathbb Q(\beta)$ and **bounded** $[O:A]$. In fact $`I\le(1+o(1))D_b`$ there, since $`J_L(O/A)\ge\min\{I,L\}`$. When the defect tends to zero, the two orders must eventually coincide. For $b\to\infty$ and $`D_b=O(1)`$ the two orders likewise coincide eventually, since a nontrivial index costs at least a constant times $b$ in (1). These conclusions about bounded defects hold at every sufficiently large prime, as shown below. The estimates do not give divergence when the orders coincide.

## A gain at each multiple of the stride

Work for now at $\beta,\gamma$ in characteristic zero, writing $B$ for the binary sums at $\beta$. Put

~~~math
       R_n=\frac{2}{n(n-1)}\sum_{j=1}^{n-1} f_j\qquad(n\ge2).
~~~

The symmetry of $B$ about its center and Ruzsa's triangle inequality give $`f_{j+k}\le f_j+f_k`$. For every positive multiple $n$ of $b$, the quantity

~~~math
              nR_n-f_n=\frac1{n-1}
                       \sum_{j=1}^{n-1}(f_j+f_{n-j}-f_n)              \tag{2}
~~~

has an extra contribution from residue classes.

Suppose first that $\gamma\in\mathbb Q(\beta)$. Partition $\gamma^jB$ into sets $`C_a`$ by coset $a$ modulo $A$. The two outer sets $B$ and $\gamma^n B$ both lie in $A$. Ruzsa's triangle inequality gives for each nonempty part

~~~math
            |B-C_a|\,|C_a-\gamma^n B|
                        \ge |B-\gamma^n B|\,|C_a|.
~~~

For either factor the sets counted in different cosets are disjoint. Cauchy–Schwarz and the symmetry of the full sets therefore give

~~~math
              f_j+f_{n-j}-f_n
                    \ge 2\ln\sum_a\sqrt{|C_a|/|B|}=:E_j .           \tag{3}
~~~

In fact the sum on the right is taken over $`G_j`$. Multiplication by the unit $\beta$ preserves $A$ bijectively, so $`E_j`$ is periodic modulo $b$ and $`E_0=0`$. It is nonnegative. Each nonzero residue class of $j$ modulo $b$ occurs $n/b$ times in (2). We get

~~~math
                     nR_n-f_n\ge \frac1b\sum_{i=0}^{b-1}E_i.          \tag{4}
~~~

If $\gamma\notin\mathbb Q(\beta)$, use instead $`E_j=S`$ when $\gamma^j\notin\mathbb Q(\beta)$ and zero otherwise. In those nonzero cases both $`f_j`$ and $`f_{n-j}`$ equal $S$ since the two summands in each reading are independent over $\mathbb Q(\beta)$. Thus (4) still holds, and the sum of the $`E_i`$ is at least $bS/2$ since the exponents with powers in $\mathbb Q(\beta)$ form a proper subgroup modulo $b$.

## Retaining all the residue classes in the average

In either case

~~~math
                 (1+O(b/m))D_b\ge \sum_{i=0}^{b-1} E_i.               \tag{5}
~~~

To prove this put $H=bm$ and $`\delta=D_b/(HF)`$. Here $F>0$ since each finite nonempty set $B$ in the field strictly increases on adding a set with at least two elements. By the [finite Tauberian comparison (3)–(4)](an-integer-denominator-for-a-small-abel-average-at-double-length.md#a-finite-tauberian-inequality-for-subadditive-sequences), $0\le\delta\le1$, $`R_n`$ decreases with $n$, $`R_{m+1}\le F`$ and

~~~math
           R_k\le(1+O(\delta))F,\qquad
           f_k/k\ge (1-O(\delta))F
                      \quad(\lfloor m/2\rfloor\le k\le m).
~~~

For the first estimate, the weights expressing $F$ as a mean of $`R_n`$ have total mass bounded below on $n\le\lfloor m/2\rfloor$, and $`R_{m+1}\ge f_H/H=(1-\delta)F`$. The second uses $H\ge 2m$ when $\delta\le1/2$ and follows from nonnegativity otherwise. Consequently

~~~math
            R_k-R_{k+1}=\frac{2}{k+1}(R_k-f_k/k)
                                \ll \delta F/m
~~~

on this interval. In particular $`R_n\le F+O(b\delta F/m)`$ whenever $n\ge m-b$.

Split $H$ into $b$ multiples $`n_a`$ of $b$, each equal to $b\lfloor m/b\rfloor$ or $b\lceil m/b\rceil$. They sum to $H$ by taking $m\bmod b$ of the larger size when the sizes differ. By subadditivity and (4),

~~~math
       f_H\le\sum_{a=1}^b f_{n_a}
             \le HF+O(b\delta HF/m)-\sum_{i=0}^{b-1}E_i .
~~~

This proves (5). For $b\mid m$ the argument uses only $`n_a=m`$.

## Spreading a uniform sum over the cosets

Assume again $\gamma\in\mathbb Q(\beta)$. Fix $i$ and put $`G=G_i`$. Its elements are generated additively by the orbit of $\gamma^i$ modulo $A$ under multiplication by $\beta$. Let $a$ be the number of nontrivial invariant factors of $G$. We prove

~~~math
                            E_i\ge(1-O(\eta))J_L(G).                 \tag{6}
~~~

There is nothing to prove if $a=0$. Write $d=\deg\beta$. Then $a\le d$ by generation from the first $d$ orbit sites. Also $S\ge d\ln 2$, since the powers through degree $d-1$ are independent and $m\lt d$ would give $s=\ln 2$.

Every $a$ consecutive orbit sites generate $G$. To see this reduce modulo $\ell G$ for a rational prime $\ell$ dividing $`|G|`$. On the vector space $G/\ell G$ the orbit spans and multiplication by $\beta$ is invertible. Thus its first $\dim(G/\ell G)\le a$ vectors span, since an earlier dependence would make their span invariant. The same holds after any shift. If the subgroup generated by the chosen $a$ sites were proper, its quotient would have a cyclic quotient of some prime order, a contradiction.

Reserve a block of $u\le m/2$ consecutive sites of $\gamma^iB$ whose removal leaves at least $`|B|e^{-2us}`$ different sums. Indeed among $\lfloor m/u\rfloor$ disjoint blocks some deletion costs at most $S/\lfloor m/u\rfloor$ by the [entropy deletion argument](the-index-of-a-powered-order-in-ordinary-binary-sums.md#reserving-disjoint-positions-in-the-original-word). It uses uniform first representatives for the distinct values. The projections after deletion are still first representatives on the retained sites, so the entropy chain rule bounds their support sizes.

Write $X$ for the sums outside this block. Suppose the block occupies $R$ cosets and choose one representative from each. Average the counts in each coset of the $R$ translates of $X$ by these representatives, obtaining numbers $`t_c`$. Then

~~~math
             t_c\le |C_c|,\qquad
             \sum_c t_c=|X|,\qquad
             t_c\le |X|/R .
~~~

Here $`C_c`$ is as in (3) with $j=i$, and the last bound holds because any one point of $X$ reaches a fixed coset under at most one chosen translation. Thus $`\sum_c\sqrt{|C_c|}\ge \sum_c t_c\sqrt{R/|X|}=\sqrt{R|X|}`$. We have proved

~~~math
                          E_i\ge\ln R-2us .                           \tag{7}
~~~

Take $k=\lfloor 1/(sL)\rfloor$, $M=\lfloor k/L\rfloor$, $u=ak$. These are positive for small enough $s$ and $u\le m/(L\ln2)\le m/2$. By the [repeated generating list estimate (3)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) on the $k$ lists of $a$ sites,

~~~math
          \ln R\ge \sum_h\ln\min\{h,M+1\}-a e^{1-k/M},
~~~

where $h$ runs over the invariant factors of $G$. Since $\ln(M+1)\ge L-2\ln L-O(1)$, $k/M\ge L$, and $2us\le2a/L$, (7) gives (6) using $`J_L(G)\ge a\ln2`$.

For the second inequality in (1), $O/A$ is the sum of the $`G_i`$, since $\gamma^b=\beta$. The truncated log count is subadditive on these sums. In fact the [extension inequality after (10)](the-average-cost-of-two-rows-in-a-powered-order.md#a-finite-binary-consequence-without-reserving-any-positions) applies at any real cutoff, and the truncated count cannot increase under a quotient by the invariant factor comparison. Hence $`\sum_i J_L(G_i)\ge J_L(O/A)`$. Also

~~~math
        J_L(G_i)\ge \min\{I,L\}\,\frac{\ln|G_i|}{I}
                                  \qquad(I>0).
~~~

Now apply the [average over arbitrary strides (1)](the-cost-of-two-residue-classes-at-composite-strides.md#a-pair-detects-a-fraction-of-the-order-index) to $`\ln|G_i|`$. This yields the other term of the maximum. The case $I=0$ is immediate.

## Lifting all the pairs for the defect

Use the [signed-sum candidate list](a-single-integer-from-the-products-of-ordinary-signed-sums.md#all-signed-sums-at-once) at length $m$. It gives at most $\exp((4\ln3+o(1))\rho m)$ candidates $\beta$, each a nontorsion unit of degree at most $m$, log measure at most $5\rho/4$, and log binary support at most $(5/2)\rho m$. At every input there is such a candidate reducing to $y$ at a prime above $p$.

For each candidate include all $2\le b\le m/2$ and all algebraic roots $\gamma$ of $X^b-\beta$. For every $1\le j\le bm$, discard the $m$-bit primes dividing the absolute norm in $\mathbb Q(\gamma)$ of a nonzero difference

~~~math
               u-u'+\gamma^j(v-v'),
~~~

where all four entries are from the binary set at $\beta$. This also tests the single row by taking $v=v'$. There are at most $e^{10\rho m}$ choices of entries per candidate. Each nonzero norm is an integer with logarithm $O(m^2\ln m)$. Indeed the degree is at most $bm$, and at each embedding $\sigma$ the modulus is at most

~~~math
               4m\max(1,|\sigma\beta|)^{m+j/b}.
~~~

The sum of $`\ln^+|\sigma\beta|`$ over the embeddings is at most $b\ln M(\beta)$. Consequently the extra choices and the number of prime divisors together cost only a polynomial factor in $m$. The log number of discarded primes is at most $(4\ln3+10)\rho m+o(m)$ as required.

At a retained prime extend the prime of reduction of $\beta$ to the splitting field of $X^b-\beta$. Some root there reduces to $z$ by reducing the factorization. For this $\gamma$ the exclusions preserve each binary set and each two-row reading through shift $bm$, so the characteristic-zero estimates apply unchanged. The exclusion does not require a relation of small degree between the two rows.

## No exceptional primes at a power bound on the defect

At **every** prime the second alternative of (1) holds for sufficiently large $m$ under the additional assumption $`D_b\le A_0m^\theta`$ with any fixed $`A_0>0`$ and $`0\le\theta<1`$. Indeed the [all-prime lift (2)](the-freiman-dimension-and-the-degree-at-small-abel-defect.md) supplies the fields and units directly. They satisfy $\mathbb Q(\gamma)=\mathbb Q(\beta)$, $\gamma^b=\beta$, $\ln M(\beta)\le s$ and $`d\ll_{A_0}m^{(1+\theta)/2}/b`$. At all shifts $1\le j\le bm$ a nonzero difference as in the preceding section has log absolute norm bounded by

~~~math
                   d\ln(4m)+2m\ln M(\beta)<\ln p .
~~~

This follows by the same embedding inequality with field degree $d$. The specified reduction is on the field elements with denominators invertible at the prime, so a difference vanishing there would have norm divisible by $p$. Thus all counts agree and the characteristic-zero proof applies. In particular there are no prime exclusions in the consequences for bounded $`D_b`$.
