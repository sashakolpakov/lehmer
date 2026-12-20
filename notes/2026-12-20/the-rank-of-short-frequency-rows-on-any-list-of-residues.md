# The rank of short frequency rows on any list of residues

A nonzero minor of the centered character matrix gives a lower bound on the entropy of an ordinary binary sum. The dependence on the squared length bound is linear in the rank estimate. There is no assumption on the size of the frequency set, on the length of the list, or on the size of the ambient group.

## A finite inequality

For an odd prime $p$ take any $a_1,\ldots,a_m\in\mathbb F_p$. Write $\langle t\rangle$ for the representative of a turn modulo one in $[-1/2,1/2)$. For $D\ge0$ let $r_D$ be the real rank of all rows

~~~math
        v_\xi=(\langle \xi a_i/p\rangle)_{i=1}^m,\qquad
            \xi\in\mathbb F_p,\qquad \|v_\xi\|_2^2\le D .
~~~

For independent fair bits $W_i$ put $X=\sum_i W_i a_i$ and write $\mathcal S$ for the set of all these sums. Set $c_0=\ln2-\tfrac12\ln(5\pi e/12)>0$. Then in nats

~~~math
        \boxed{\displaystyle
              \ln|\mathcal S|\ \ge\ \mathsf H(X)
                     \ \ge\ \frac{c_0}{4(1+D)}r_D .}                \tag{1}
~~~

This also holds for a list in any abelian group and rows $(\langle\chi(a_i)\rangle)_i$ from any family of additive characters with values in $\mathbb R/\mathbb Z$. In particular if each row at the prime has an extra arbitrary common turn $\psi$, apply (1) in $\mathbb F_p\oplus\mathbb Z$ to $(a_i,1)$. For the original sum without the count, subtract at most $\ln(m+1)$ from the entropy lower bound.

For successive powers $a_i=x^{i-1}$ the inequality holds at every width separately. For example, fix $D>0$ and $0<\theta<1$. Before the first width at which $r_D<\theta m$, the log number of ordinary binary sums is at least $c_0\theta m/(4(1+D))$. At an $n$-bit prime with $x$ of order at least $n$ and $b$ the ceiling of the base-two log count on the first $n$ powers, such a crossing must occur by width

~~~math
                      \left\lfloor\frac{4(1+D)b\ln2}{c_0\theta}
                                             \right\rfloor+1
~~~

if that width is at most $n$, since each prefix gives a subset of the final sums. For uniform growth it would suffice to force a rank proportional to the width at some width comparable to $n$ with a fixed cutoff. The inequality does not supply that lower bound.

## Recovering real readings from residues

Choose $r=r_D$ independent rows and restrict to $r$ columns giving a nonsingular matrix $A$. We may assume $r>0$. For a subset $J$ of these columns let $X_J$ be the group sum on $J$ alone. By conditioning on all other bits, $\mathsf H(X)\ge\mathsf H(X_J)$.

Take a basis of the rows restricted to $J$, with index set $I(J)$. Its size is $|J|$ by invertibility of $A$. For each $i\in I(J)$ put

~~~math
                 S_i=\sum_{j\in J} A_{ij}W_j,\qquad
                 E_i=\sum_{j\in J} A_{ij}^2.
~~~

The vector of the $S_i$ determines the bits on $J$ by real linear algebra. For each row its value modulo one is known from $X_J$ by the character identity. Hence

~~~math
                 \mathsf H(X_J)\ge |J|\ln2-
                         \sum_{i\in I(J)}\mathsf H(S_i\mid X_J).
                                                                         \tag{2}
~~~

Given a value of $X_J$, the conditional law of $S_i$ is supported on a translate of the integers. Add independent uniform noise on $[-1/2,1/2]$. The conditional differential entropy is exactly the original discrete entropy since the unit intervals have disjoint interiors. Bound this differential entropy by that of a Gaussian with the same variance, average over $X_J$, and use concavity of the logarithm and the law of total variance. This gives

~~~math
           \mathsf H(S_i\mid X_J)\le
              \tfrac12\ln\!\left(2\pi e(E_i/4+1/12)\right) .        \tag{3}
~~~

Only a bound on the **average** energy of the selected rows is now needed.

## Sampling columns before taking a row basis

Choose $J$ by independent retention of columns with probability $q=1/(4(1+D))$, independently of the bits. Use the greedy row basis in a fixed order. The [selection bound (3)](one-low-rank-matrix-after-erasing-an-arbitrary-set-of-positions.md#paying-for-the-rows-that-survive-selection) gives

~~~math
         \mathbb E_J\sum_{i\in I(J)} E_i
                  \le (qD+1/4)\mathbb E_J |J|\le\tfrac12 q r .     \tag{4}
~~~

Indeed for column $j$ the basis selected without it is contained in the basis with it, since a row independent of its predecessors stays independent on more columns. The event of selection without $j$ is independent of retaining $j$. The expected charge from those rows, summed over the columns, is at most $qD$ times the expected final rank. When $j$ is retained there is just one additional selected row by column independence. Its charge for that column is at most $1/4$.

Average (2) over $J$. By Jensen applied over the pairs of a sample and a selected row, with total mass $\mathbb E_J|J|=qr$, the mean loss per row in (3) is at most

~~~math
               \tfrac12\ln\!\left(2\pi e(1/8+1/12)\right)
                             =\tfrac12\ln(5\pi e/12).
~~~

This proves (1). It complements the [frequency volume inequality](entropy-and-the-volume-of-a-short-frequency-set-in-a-prime-cycle.md#the-finite-inequalities), which uses the cardinality of the short set and can save more at small radii.

## A direct estimate for sparse bits

There is also a version that keeps all the columns of the minor. Use independent bits of mean $t\in(0,1/2]$ and denote their group sum by $X_t$. Write $\mathcal H(t)=-t\ln t-(1-t)\ln(1-t)$. For an absolute $C$,

~~~math
       \boxed{\displaystyle
           \mathsf H(X_t)\ge r_D\big(\mathcal H(t)-C Dt\big)
                         \qquad (Dt\le1/2).}                       \tag{5}
~~~

In particular the coefficient of $t\ln(1/t)$ here is one for every fixed $D$. A single coefficient of size $1/2$ can cause rounding ambiguity with probability of order $t$. The residue already indicates when the value is near the rounding boundary, which avoids paying a binary entropy for that entire event.

For the proof we may assume $D>0$. Consider one row on the nonsingular minor. Write $c_j$ for its entries, $S=\sum_j c_j(W_j-t)$ for the centered real sum, $R=\langle S\rangle$ and $N=S-R$. Thus $|c_j|\le1/2$, $\sum c_j^2\le D$ and $R$ is known from the group sum on the minor, including the deterministic centering. We prove

~~~math
                         \mathsf H(S\mid R)\ll Dt .                 \tag{6}
~~~

Put $v=Dt$, and $`V=N\mathbf1_{\{|S|\ge3/4\}}`$. If $V\ne0$ the pair $(V,R)$ determines $S$. If $V=0$ then $|S|<3/4$ and there is only one possible value unless $|R|\ge1/4$, in which case there are at most two. Consequently

~~~math
    \mathsf H(S\mid R)\le\mathsf H(V)+(\ln2)\Pr\{|R|\ge1/4\}
                          \le\mathsf H(V)+16(\ln2)v .              \tag{7}
~~~

The last step uses $\mathop{\mathrm{Var}}S\le v$ and $|R|\le|S|$.

For $u\ge0$ and each sign, the exponential series for a centered random variable $Z$ bounded in magnitude by $1/2$ gives

~~~math
       \mathbb E e^{\pm uZ}\le
             1+4\mathbb E Z^2\,(e^{u/2}-1-u/2).
~~~

Indeed the absolute moments of order $j\ge2$ are at most $2^{2-j}\mathbb E Z^2$. Apply this to the independent summands of $S$ and take $u=2\ln(1/v)$. Then

~~~math
       \Pr\{|S|\ge y\}\le
         2\exp\!\left(4v(e^{u/2}-1-u/2)-uy\right)
                         \le2e^4 v^{2y}\qquad(y\ge0) .
~~~

It follows by summing integer tails that

~~~math
         \mathbb E|V|\le
             2e^4\left(v^{3/2}+\sum_{j\ge2}v^{2j-1}\right)
                           \ll v^{3/2}.
~~~

Here $|V|\ge j$ for $j\ge2$ requires $|S|\ge j-1/2$. Comparison to a geometric law of mean $a=\mathbb E|V|$ bounds the entropy of the absolute value by $(1+a)\ln(1+a)-a\ln a$, taking the continuous value at zero. Its sign costs at most $a\ln2$. Hence $\mathsf H(V)=O(v^{3/2}\ln(2/v))=O(v)$ for $v\le1/2$. This proves (6) by (7).

Finally apply (2) to all $r_D$ columns of the minor with $r_D\mathcal H(t)$ in place of $|J|\ln2$. The residue in each row is determined by the group sum on the minor, so (6) bounds every conditional entropy there. Independent addition of the remaining columns proves (5).
