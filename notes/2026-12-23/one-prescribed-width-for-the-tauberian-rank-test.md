# One prescribed width for the Tauberian rank test

The [rank test](the-number-of-popular-translates-of-distinct-binary-sums.md#a-test-using-only-ranks-and-cardinalities) used arbitrarily long words at each fixed index. We can prescribe **one finite width at each index**, and allow a choice among exponentially many primes. The comparison and target use only integers.

## The finite inequality

For any integer $k\ge4$ set

~~~math
    b=\lceil\log_2 k\rceil,\qquad c=\lceil\log_2 b\rceil,\qquad
    n=kb^8,\qquad q=2^{n-kb^2},\qquad
                     T=\lceil14kc^3/b^4\rceil .
~~~

Take the $n$-bit primes $p$ and $x$ of order at least $n$ in $`\mathbb F_p^\times`$. For each pair calculate

~~~math
   A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
   r(z)=\#\{(a,b')\in A^2:a+b'=z\},\qquad m=m(A),
~~~

where $m$ is the $`|A|`$-th largest entry of the list of all $r(z)$, with ties repeated. Form the score

~~~math
                        \frac{m^n}{|A|^{n+k}} .                       \tag{1}
~~~

Keep the largest score at each prime. Call an input **eligible for selection** if its score is at least the $q$-th largest of the prime scores. Thus one can take a global maximizer, or use the freedom to look at the best $q$ primes, including all ties. There are enough primes for large $k$.

**Sufficient inequality.** For each sufficiently large $k$, find one eligible input with

~~~math
                            \boxed{2^T m\ge |A|.}                    \tag{2}
~~~

Then there is an absolute $\epsilon>0$ with $`|A|\ge e^{\epsilon n}`$ at every sufficiently large bit length and every input of order at least that length. We prove the implication below. Inequality (2) remains open.

The same implication holds if the entire selection is made only over the order interval

~~~math
           2^{\lfloor n/2\rfloor-kb^2}
                    <\mathop{\mathrm{ord}}_p(x)\le(p-1)/2.               \tag{3}
~~~

In this version omit any primes with no such multiplier. One can also replace (2) by

~~~math
           |A+A|\le 2^{\lceil67kc^3/b^4\rceil}|A| .                  \tag{4}
~~~

The two inequalities can even alternate with the index. These tests have infinitely many indices. The width and the number of operations at each index are finite, with no claim of practical running time.

## Exact upper limits if growth fails

Use natural logarithms for the analysis. Put

~~~math
       a=\tfrac12\ln(4/3),\qquad c_1=\ln(3\sqrt3/4),\qquad
       L(k)=\frac{(\ln\ln k)^3}{(\ln k)^3},\qquad
       \lambda(k)=\frac{L(k)}{\ln k}.
~~~

Suppose uniform exponential growth fails. At each index take **any** eligible input, and write

~~~math
     V_k=\ln(|A|/m),\qquad K_k=\ln(|A+A|/|A|),\qquad S_k=\ln|A|.
~~~

Then, with $`A_*`$ defined by the [exposed degree records (1)](exposed-degree-records-and-the-tauberian-threshold.md#degree-records),

~~~math
 \boxed{\displaystyle
     \limsup_{k\to\infty}\frac{V_k}{k\lambda(k)}
       =\frac{a}{\ln2}\limsup_{k\to\infty}\frac{K_k}{k\lambda(k)}
       =c_1 A_*\ \ge\ 27/4.}                                        \tag{5}
~~~

These are equalities in the extended reals. They apply separately to inputs chosen to minimize either loss among the eligible ones. Since

~~~math
 \frac{\lceil Ckc^3/b^4\rceil\ln2}{k\lambda(k)}
                       \longrightarrow C(\ln2)^2 ,
~~~

the inequalities $`14(\ln2)^2<27/4`$ and $`67a\ln2<27/4`$ prove the two sufficient tests. In particular, under failure there are infinitely many indices at which (2) fails simultaneously at **all** eligible inputs, hence at the best input of each of at least $2^{n-o(n)}$ distinct primes.

The proof of (5) will use the [finite width theorem](finite-width-moments-and-the-ranked-representation-count.md#the-simultaneous-limit). Its rate hypothesis is obtained inside the proof, only in the case of a finite upper limit.

## Realizing a competitor at many primes

Write $\tau=10^{-5}$ and $X=2^n$. For every fixed $`C_0>0`$ and sufficiently large $k$, each nontorsion unit $\theta$ of degree $`d\le C_0 k`$ and log Mahler measure $H\le\tau$ supplies reductions satisfying (3) for at least $q$ primes in $(X/2,X]$.

For details let $E=\mathbb Q(\sqrt\theta)$, $D=[E:\mathbb Q]\le2d$. The log Mahler measure of $\sqrt\theta$ is $DH/(2d)\le H$. The Vandermonde bound on the power basis gives $`\ln|\Delta_E|\le D\ln D+2(D-1)H`$, so $`\ln(|\Delta_E|D^D)=O_{C_0}(k\ln k)`$. Apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension $E/E$. At $X$ and $X/2$ the **relative** errors tend uniformly to zero since both $`\ln X/\ln(|\Delta_E|D^D)`$ and $\ln X/D$ tend to infinity.

The main term is $`\mathop{\mathrm{Li}}(u)`$ or, with a possible exceptional zero $\beta>1/2$, the difference

~~~math
         M(u)=\mathop{\mathrm{Li}}(u)-\mathop{\mathrm{Li}}(u^\beta)
                        =\int_\beta^1 \frac{u^v}{v}\,dv .
~~~

Here $M(X/2)\le 2^{-\beta}M(X)$, and $`M(X)\gg X\min(1-\beta,1/\ln X)\ge X e^{-O_{C_0}(k\ln k)}`$ by the Stark bound (1.4) there. Thus taking the difference of prime counts retains this order of lower bound even in the exceptional case. The same bound without the exceptional term is immediate. Discard at most $D\sqrt X$ prime ideals of higher residue degree and divide by $D$ to count distinct rational primes.

Each surviving degree-one reduction of $\theta$ is a square. For $R=2^{\lfloor n/2\rfloor-kb^2}$ every prime admitting such a reduction of order at most $R$ divides the product of the norms of $\theta^j-1$ for $1\le j\le R$. The log absolute value of this nonzero integer is at most $dR\ln2+H R(R+1)/2$. This is $o(X e^{-C k\ln k})$ for any fixed $C$, leaving at least $q$ primes, as asserted. This argument does not need to exclude exceptional zeros.

## The costs at one width

For a unit used as above, the norm bound $`nH+d\ln(2n)<\ln p`$ for large $k$ shows that the whole binary and double-sum partitions survive reduction. Write $S,V,K$ for the three statistics at the unit itself. We have

~~~math
        nH\le S\le nH+O(d\ln n),\qquad
             0\le V\le K+O(1),\qquad K=O(d\ln n).                   \tag{6}
~~~

The first lower bound is the [contracting volume inequality (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain). The upper bounds on $S$ and $S+K$ follow by [norm packing](finite-width-moments-and-the-ranked-representation-count.md#a-lower-bound-in-prime-cycles-from-the-doubling-alone). For the middle inequality put $`N=|A|\ge2`$ and $`E(A)=\sum_z r(z)^2/N^3`$. Order the lifted set by an injective real linear reading on its differences. For each positive difference $z$, let $f(z)$ be its multiplicity. The sum of any $j$ distinct such multiplicities is at most $`\sum_{i=1}^N\min(j,i-1)`$ by counting predecessors of each point. Hence the decreasing list of positive multiplicities is majorized by $N-1,N-2,\ldots,1$ padded by zeros. Squaring and adding the negative and zero differences gives

~~~math
        E(A)\le (2+N^{-2})/3\le3/4 .
~~~

Here sum and difference counts have the same squared sum by counting additive quadruples. By Cauchy–Schwarz the top $N$ entries of the sum list carry at most $\sqrt{E(A)}N^2$ pairs. Each remaining entry is at most $m$, so $`m|A+A|\ge(1-\sqrt{3/4})N^2`$, as required.

Conversely suppose $`S_k/n\to0`$ and $`V_k=o(k)`$ for a sequence of finite inputs. Each one lifts for all large $k$ to a unit of degree $`d_k`$ and log measure $`H_k`$ with

~~~math
                  d_k\ll 1+V_k,\qquad H_k\le S_k/n.                  \tag{7}
~~~

Indeed $`E(A)\ge (m/|A|)^2=e^{-2V_k}`$. Apply the [energy subset argument](a-tauberian-bound-from-the-additive-energy-of-distinct-sums.md#positive-energy-forces-a-finite-list) with this value to obtain a subset with log size loss and log doubling both $`O(1+V_k)`$. Their sum is below $2n/(\ln n)^7$ eventually. The [finite degree estimate (3)](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) proves (7). The norm bound again transfers both partitions.

One last estimate will be used for any sequence with $d=O(k)$ and $H\ln k\to0$. At index $k$ and also at any index comparable to $k$, these same units give

~~~math
    V=a d+o(d+k\lambda(k)),\qquad
    K=(\ln2)d+o(d+k\lambda(k)),\qquad
    k(S/n-H)=o(d).                                                    \tag{8}
~~~

For the last estimate use (6), with the width at the index in question. When $`d<k/(\ln k)^6`$ the first two follow from (6) since $d\ln n=o(k\lambda(k))$. Otherwise the width lies between $d(\ln d)^6$ and $d(\ln d)^{15}$ for large $k$, giving both estimates by the [finite width formulas (2)](finite-width-moments-and-the-ranked-representation-count.md#the-simultaneous-limit).

## Comparing the selected costs with degree records

Write $`W_k=V_k+kS_k/n`$, the negative log of the selected score divided by $n$. The only property of the selection needed below is

~~~math
                W_k\le V+kS/n                                       \tag{9}
~~~

for **every** competitor in (6), uniformly for $`d\le C_0 k`$. Indeed that competitor occurs at $q$ distinct primes with the same score, by the order calculation. This works for either order convention.

Under failure of uniform growth, nontorsion units have arbitrarily small positive log measures by the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). Compare with each fixed such unit in (9). By (6), $`W_k/k\to0`$. Thus (7) applies to all selections, and $`d_k=o(k)`$.

Use the real degree price $a$ to form

~~~math
    G_k=\min\big(\{\tau k\}\cup
                   \{kH+a d:0\lt H\le\tau\}\big),
~~~

minimizing over nontorsion units. Write $D(k)$ for any winning degree, using zero for the clip. By comparison with fixed units $`G_k/k\to0`$, so the clip disappears eventually. By the [degree record formula and its entry time proof](exposed-degree-records-and-the-tauberian-threshold.md#transferring-the-upper-limit-to-degrees-alone),

~~~math
       \limsup_k\frac{a D(k)}{k\lambda(k)}=c_1 A_*\ge 27/4 .          \tag{10}
~~~

Indeed the change from $`c_1`$ to $a$ scales each entry time by $`a/c_1`$, with a factor tending to one in $\lambda$.

Suppose either the upper limit in (10) or the one for $`V_k`$ in (5) is finite. We first show that all winning units for the two costs satisfy the hypothesis of (8).

* If (10) is finite, sum the one-step comparison $`0\le G_{k-1}/(k-1)-G_k/k\le aD(k)/(k(k-1))`$ to infinity. The [integral estimate](the-sharp-energy-cost-at-small-logarithmic-rates.md#the-threshold-at-all-indices) gives $`G_k/k=O(L(k))`$. Thus its winners satisfy (8). Testing them by (9) gives $`W_k\le G_k+o(k\lambda(k))`$.
* If the upper limit for $`V_k`$ is finite, (7) gives $`d_k=O(k\lambda(k))`$. Test the lifted unit from $2k$ at $k$ using (6) and (9). Since $`W_{2k}/(2k)\ge H_{2k}`$, this yields

~~~math
            W_k/k-W_{2k}/(2k)\ll \lambda(k)\ln k=L(k).
~~~

In the second case sum along $k,2k,4k,\ldots$ to obtain $`W_k/k=O(L(k)\ln k)`$ by integral comparison, since $`W_j/j\to0`$. Testing the selected lift in $`G_k`$ gives $`G_k\le W_k+a d_k`$. In both cases $`G_k/k`$ and $`W_k/k`$ are $o(1/\ln k)$, and hence (8) applies to both families.

Let $`e_k=k\lambda(k)`$. Fix $t>1$, put $u=\lfloor tk\rfloor$, $s=u/k$. By (8) and (9),

~~~math
   W_k=kH_k+a d_k+o(d_k+e_k),\qquad
   G_k\le W_k+o(d_k+e_k),\qquad
   W_k\le G_k+o(D(k)+e_k).
~~~

To compare winning degrees, use the winner of $`G_k`$ at $`W_u`$ and the lift from $`W_u`$ at $`W_k`$. This gives

~~~math
 \begin{aligned}
  (s-1)aD(k)-o(D(k)+d_k+e_k)
                      &\le sW_k-W_u
                      \\ &\le (s-1)a d_u+o(d_u+e_k).
 \end{aligned}                                                       \tag{11}
~~~

In the other direction the competitor from $`W_k`$ in $`G_u`$, and the winner of $`G_u`$ in $`G_k`$, give

~~~math
  (s-1)a d_k-o(D(k)+d_k+e_k)
                   \le sG_k-G_u\le(s-1)aD(u).                       \tag{12}
~~~

If $`d_k=O(e_k)`$, (11) gives $`D(k)=O(e_k)`$ by absorption, since $`e_u/e_k\to t`$. If $`D(k)=O(e_k)`$, use (12) in the same way. Now all errors are $`o(e_k)`$. Divide by $`e_k`$, take upper limits and send $t$ down to one. The normalized degrees have the same upper limit. By (8), (10) gives (5).

If neither upper limit is finite, the one for $`K_k`$ is infinite as well by (6) applied to the selected lifts. This proves (5) in all cases.

Suppose at every sufficiently large $k$ we can choose an eligible input satisfying at least one of (2) and (4). Then (6) gives $`V_k=O(e_k)`$ throughout. Under failure the proof just given therefore yields $`d_k=O(e_k)`$, and (8) gives $`V_k=(a/\ln2)K_k+o(e_k)`$. Either inequality now bounds $`V_k/e_k`$ by $\max(14(\ln2)^2,67a\ln2)+o(1)$, contradicting (5). In particular under failure **both** inequalities fail simultaneously for all eligible inputs at infinitely many indices.

At each index the word length, order interval, comparison and target are fully specified. The remaining question is to prove at least one of (2) and (4) for some eligible input at every sufficiently large index. The finite width estimates do not supply that final bound.
