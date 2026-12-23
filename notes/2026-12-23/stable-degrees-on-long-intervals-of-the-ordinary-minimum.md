# Stable degrees on long intervals of the ordinary minimum

## A choice of endpoints

For a nonzero scalar $y$ in a field set

~~~math
     A_m(y)=\sum_{j=0}^{m-1}\{0,y^j\},\qquad S_y(m)=\ln|A_m(y)|.
~~~

Let $r(m)$ be the minimum of $`S_y(m)/m`$ at $m^3$-bit primes with $y$ of order at least $m^3$. For large $m$ this is also the [minimum over nontorsion algebraic units](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). Every winning prime input lifts to such a winning unit with the same binary partition. For an algebraic unit $\alpha$ write $`H_\alpha`$ for the log Mahler measure of its minimal polynomial, and use $`H_R`$ for the log measure of a polynomial $R$.

Assume uniform exponential growth fails. Prescribe **any** nonnegative integers $`T_i=o(i)`$, for example $\lfloor\sqrt i\rfloor$. There is a sequence of the [simultaneous endpoints (14)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#a-common-exponential-law-on-a-growing-interval) satisfying also the [overlap estimates (11)](the-shift-of-an-overlap-at-every-short-scale.md#endpoints-with-arbitrarily-small-relative-losses-over-three-doublings) with $`2^i\le n<2^{i+1}`$. At these endpoints put $s=r(n)$ and $`D_i=n2^{T_i}`$. Then $s\to0$ and

~~~math
  \boxed{\begin{aligned}
      & r(v)\sim s\qquad (n\le v\le D_i),
      \\ & H_\beta\ge (1-o(1))s
         \qquad(\beta\ \text{a nontorsion unit of degree at most }D_i).
  \end{aligned}}                                                       \tag{1}
~~~

Every asymptotic estimate below is uniform over the indicated choices. The degree range can be $n$ times any prescribed $2^{o(i)}$ factor. The argument gives no fixed positive extra power of $n$.

### Finding long intervals of small total loss

Recall the [dyadic loss formula (12)](the-shift-of-an-overlap-at-every-short-scale.md#endpoints-with-arbitrarily-small-relative-losses-over-three-doublings). Write $N=2^i$, $`s_i=r(N)`$, let $`L_i`$ be the least power of two at least $`s_i^{-\beta_0}`$ with $`\beta_0>0`$ sufficiently small as in that result, and use $`h=N/L_i`$, $n=N+jh$, $S=nr(n)$, $`0\le j<L_i`$. There is a nonincreasing $`g_*`$ with $`g_*(v)\sim r(v)`$ on the tail. With $`a_{i,j}=(S/h)\ln(g_*(n)/g_*(n+h))`$ and the simultaneous errors $`\mathcal D_{i,j}`$ of the cited result, for some $\gamma>0$ we have

~~~math
 \begin{aligned}
  B_i&=\ln\frac{g_*(2^i)}{g_*(2^{i+1})}
      =\sum_j\frac{ha_{i,j}}S,\qquad B_{i+1}\ge B_i/2,
   \\ &\sum_i B_i=\infty,\qquad \sum_{i\le J}B_i\ll\ln(2J),
       \qquad \sum_{i\ge I}s_i^{-\gamma}
             \sum_j\frac{\mathcal D_{i,j}}S\ll s_I^\gamma .
 \end{aligned} \tag{2}
~~~

Here and below we start sufficiently far out. These estimates use $`s_i\gg i^{-3}`$.

Use the nondecreasing window length

~~~math
        U_i=2\lceil\sqrt i\rceil+\max_{k\le i}T_k+5=o(i).
~~~

For fixed $\tau>0$ call $i$ good if $`\sum_{u=i}^{i+U_i}B_u<\tau`$. We claim

~~~math
                      \sum_{i\ {\rm good}}B_i=\infty .                 \tag{3}
~~~

This is immediate if there are finitely many bad indices. Otherwise infinitely many bad $i$ are followed by at least $`U_i`$ consecutive good indices. Indeed, if this failed, every sufficiently late bad index would have a later bad index within $`U_i`$ steps. Starting at a late bad $`i_1`$, take $`i_{k+1}`$ to be the first bad index strictly past $`i_k+U_{i_k}`$. Apply the supposed property to the last bad index at or before $`i_k+U_{i_k}`$. This gives

~~~math
     i_{k+1}\le i_k+U_{i_k}+U_{i_k+U_{i_k}}=(1+o(1))i_k .
~~~

Thus $`\ln i_k=o(k)`$ by averaging successive log increments. Yet the $k$ disjoint bad windows contribute at least $k\tau$ to the sum up to $`i_k+U_{i_k}`$, contrary to (2).

For each bad $i$ followed by $`U_i`$ good indices, if $`B_i\ge\tau/2`$ then $`B_{i+1}\ge\tau/4`$. Otherwise the following $`U_i`$ indices carry at least $\tau/2$. These good blocks are disjoint, proving (3).

By (2) and (3) one can choose arbitrarily late good endpoints with $`a_{i,j}>0`$ and $`s_i^{-\gamma}\mathcal D_{i,j}/(ha_{i,j})`$ arbitrarily small. Send $\tau$ to zero diagonally. This is exactly the selection for the simultaneous estimates, now with

~~~math
              r(v)\sim s\qquad(2^i\le v\le W_i=2^{i+U_i})
~~~

by monotonicity of $`g_*`$. In particular $r(8n)\sim s$, so the deduction of (11) in the overlap proof applies unchanged. This argument does not require or assert an individual lower bound $`B_i\ge s_i^\xi`$.

### Measuring all small degrees

For any nontorsion unit $\beta$ of degree $d$ the [elementary packing argument](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#what-minimality-says-about-the-algebraic-unit) gives

~~~math
       W_i r(W_i)\le S_\beta(W_i)\le W_i H_\beta+d\ln(1+2W_i).
~~~

Indeed distinct readings differ in some embedding by at least one, by the integral norm of their difference. Pack balls of radius $1/2$ in maximum embedding norm inside the coordinate bounds $`W_i\max(1,|\sigma\beta|)^{W_i}+1/2`$, counting complex coordinates twice. For $`d\le D_i`$ the error divided by $`W_i`$ is $O(i2^{-2\sqrt i})=o(s)$ by (2) and the dyadic lower bound. This proves (1).

## One simple nontorsion factor at every winner

Take any $`n\le v\le D_i`$ and any winning unit $\alpha$ there, with minimal polynomial $P$. Let $G$ be the monic gcd of the greatest-rank ordinary optimizer at price $\ln\sqrt2$ in its width-$`v`$ integer kernel. Write $`E_G(m)`$ for the log covolume of the first $m$ coefficient shifts minus $`mH_G`$. The [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give

~~~math
       P\mid G,\quad d_G=\deg G\le v,\quad
       0\lt X=S_\alpha(v)-vH_G,\qquad
       E_G(v)+d_G\ln(1/r(v))\ll X .
~~~

Here $G$ is integral with unit end coefficients. By (1), each nontorsion factor costs at least $(1-o(1))s$, whereas $`H_G\le r(v)\sim s`$. Thus

~~~math
 \boxed{\quad G=P C,\quad C\ \text{a product of cyclotomic polynomials},
       \qquad H_P=H_G\sim s,\qquad X=o(vs).\quad}                      \tag{4}
~~~

The empty product is allowed. In particular $P$ has multiplicity one. The same nontorsion part holds for every [intermediate weighted gcd](a-submodular-formula-for-all-alphabets.md#all-shifts-of-the-gcd-at-the-original-width).

Here is the count at later lengths for this same unit. There is an absolute $`c_0>0`$ with

~~~math
       S_\beta(m)/m\ge \min(c_0,H_\beta)
~~~

for every nontorsion unit and every $m\ge1$. Indeed below $`c_0`$ the same native estimate gives a monic multiple of its minimal polynomial of log measure at most the rate. For $m\ge v$ the [angular comparison (4), (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
    E_G(m)\ll (E_G(v)+d_G)
             \left(1+\frac{\ln(m/v)}{\ln(v/d_G)}\right).
~~~

Since $`\ln(v/d_G)\gg\ell=\ln(1/s)`$, the [recurrence volume estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and (4) give

~~~math
    0\le S_\alpha(m)-mH_P
         \ll X\left(1+\frac{\ln(m/v)}\ell\right)\qquad(m\ge v).        \tag{5}
~~~

In particular the rate of each winning unit stays asymptotic to $s$ at **all** later lengths, even beyond the interval in (1). The minimizing unit may change.

## Powers at the original prime

Fix the same $v,\alpha$ as in (4). For $t\ge1$ write

~~~math
       e_t=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)],\qquad
       k_t=t/e_t .
~~~

Then $`k_t`$ is an integer and $`k_t\ge\sqrt t`$. Every $w\ge1$ satisfies

~~~math
                 S_{\alpha^t}(w)/w\ge\min(c_0,k_t H_P).              \tag{6}
~~~

Moreover if $tw\ge v$ and $`k_t H_P\le c_0`$ then

~~~math
   \boxed{\displaystyle
       S_{\alpha^t}(w)=w k_t H_P+
             O\left(\frac{X}{e_t}
                     \left(1+\frac{\ln(tw/v)}\ell\right)\right)
                     \sim w k_t s.}                                  \tag{7}
~~~

For a winning prime input $x$ lifting to $\alpha$, both conclusions hold with $x$ in place of $\alpha$ whenever $tw\le v^3$. In fact for $1\le t\le v^2$ the two **ordinary counts at that prime** determine the degree loss exactly on the slow powers,

~~~math
  \boxed{\displaystyle
    S_{x^t}(v)/v\lt c_0
       \quad\Longrightarrow\quad
    e_t=\left\lfloor\frac{S_x(tv)}{S_{x^t}(v)}\right\rfloor .}         \tag{8}
~~~

All $`t\le c_0/(2s)`$ meet this test for large $i$.

### The field indices

We verify the two inputs to the [cyclic group argument (6)](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#a-cyclic-group-and-the-orders-of-the-conjugate-ratios).

First, $P$ admits [no full substitution](one-residue-class-after-disclosing-the-other-reading.md#no-full-substitution-near-the-minimum). Here is a short proof for an exact winner. If $P=R(X^a)$ for $a\ge2$ then $R$ is the minimal polynomial of $\alpha^a$, and $`a\le\deg P<v`$. Splitting the $v$ positions modulo $a$ gives $a$ independent readings at $\alpha^a$ by linear independence over $\mathbb Q(\alpha^a)$. Thus the product of their counts equals $`|A_v(\alpha)|`$. Concatenating these lengths at $\alpha^a$ gives at most this many readings, hence equality by minimality. Since $`r(v)<\ln2`$, there is a nonzero signed relation at $\alpha^a$ in $v$ positions. Shift one of shortest span to straddle the first cut in the concatenation. This is possible at any interior cut because the span is positive and less than $v$. Its nonempty initial piece has nonzero value by minimal span. Splitting positive and negative digits now gives two distinct tuples of block readings with equal concatenated value, a contradiction.

Second, put $L=\mathbb Q(\alpha)$ and let $E\subseteq L$ be any subfield containing a positive power of $\alpha$. Put $b=[L:E]$. The norm $`u=\mathop{\mathrm{Norm}}_{L/E}\alpha`$ is a root of unity times $\alpha^b$, since the conjugates over $E$ are torsion multiples. The integers $j$ with $\xi\alpha^j\in E$ for some root of unity $\xi\in L$ form a subgroup containing $b$. For $j>0$ each such unit has log measure at most $`(j/b)H_P`$ by summing positive logarithms over embeddings, with $b$ extensions per embedding of $E$. Its degree is at most $`D_i`$, so (1) and (4) exclude every proper positive divisor of $b$. Thus the subgroup is exactly $b\mathbb Z$. In addition $u$ generates $E$ since

~~~math
                 [E:\mathbb Q(u)]H_u=H_P
~~~

and both heights are at least $(1-o(1))s$.

For clarity, the square root estimate follows directly from these inputs. Take $E=\mathbb Q(\alpha^t)$ and $`b=e_t`$, so $b\mid t$. Write $\mu(L)$ for the roots of unity in $L$. For $f=[L:E(\mu(L))]$ the norm to $E(\mu(L))$ shows that $\alpha^f\in E(\mu(L))$. Thus the minimal polynomial of $\alpha^f$ composed with $X^f$ has degree at most $\deg P$ and is divisible by $P$. The substitution exclusion gives $f=1$. Hence $L/E$ is abelian, obtained by adjoining roots of unity.

For $g$ in its Galois group let $`\xi_g=g(\alpha)/\alpha`$ and let $`a_g`$ be its action exponent on $\mu(L)$. The $`\xi_g`$ generate a cyclic group of order $w$ dividing $t$. The action on this group is faithful. Otherwise an element $g$ of prime order $q$ acting trivially there has $`g^j(\alpha)=\xi_g^j\alpha`$ and fixes $\alpha^q$. Its fixed field has index $q$, again giving a full substitution. Also $\alpha^w\in E$, so $b\mid w$. Commutation gives $`\xi_h^{a_g-1}=\xi_g^{a_h-1}`$, hence $`\alpha^{a_g-1}/\xi_g\in E`$ for each $g$. The subgroup calculation gives $`a_g\equiv1\bmod b`$. Thus the $b$ distinct actions modulo $w$ all lie in one residue class modulo $b$. There are just $w/b$ such residues modulo $w$, proving $b^2\le w\le t$.

### The two counts

We have $`H_{\alpha^t}=k_t H_P`$ by summing over embeddings. The lower bound preceding (5) proves (6). Conversely the positions

~~~math
           a+jt,\qquad 0\le a\lt e_t,\qquad 0\le j\lt w
~~~

fit in $tw$ positions and give $`e_t`$ independent copies of the reading at $\alpha^t$, since the first $`e_t`$ powers of $\alpha$ are independent over $\mathbb Q(\alpha^t)$. Therefore

~~~math
             e_t S_{\alpha^t}(w)\le S_\alpha(tw).
~~~

Apply (5) to get the upper estimate in (7), valid even without the restriction on $`k_t H_P`$. In the range of (7) the relative error is $O(X/(vs))=o(1)$ since $(1+\ln z)/z\le1$ for $z\ge1$.

For $tw\le v^3$ all equalities of binary readings in the first $tw$ powers lift from the prime. A nonzero signed difference has log absolute norm at most

~~~math
                 tw H_P+\deg(P)\ln(tw)=o(v^3)<\ln p .
~~~

It cannot reduce to zero. This includes both counts in (8).

Finally the hypothesis in (8) implies $`k_t H_P<c_0`$ by (6), so $`t\le k_t^2\ll s^{-2}`$. Using (5) at $tv$ and the lower bound at $x^t$ gives

~~~math
       0\le\frac{S_x(tv)}{S_{x^t}(v)}-e_t
          \ll\frac{X}{v k_t H_P}=o(1).
~~~

This proves (8). For $`1\le t\le c_0/(2s)`$ use $`S_{x^t}(v)\le S_x(tv)\le t S_x(v)`$ and $r(v)\sim s$.

The integer multipliers in (7) constrain the rate at every ordinary winner along these intervals. They leave open whether the common scale $s$ can tend to zero.
