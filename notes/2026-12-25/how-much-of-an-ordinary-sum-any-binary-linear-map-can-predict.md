# How much of an ordinary sum any binary linear map can predict

## A bound on information and on lists of guesses

Take any odd prime $p$, any nonzero $x$ in its field and independent fair bits $B_i$ on $`D=\{0,\ldots,n-1\}`$. Form

~~~math
 X=\sum_{i\in D}B_i x^i\bmod p,\qquad
 L=\sum_{i\in D} B_i a_i\in\mathbb F_2^k,\qquad H=\mathsf H(X).
~~~

The columns $a_i$ are arbitrary and fixed in advance. We take $k$ to be their rank. All logarithms and entropies use nats. For $r\ge0$ put

~~~math
 b_n(r)=\min\left\{1,\ \inf_{J\ge1,\ J\ {\rm integer}}
                   \frac{2+16\cdot 2^J r/n}{J}\right\}.
~~~

**Theorem.** For every such binary linear observation,

~~~math
             \boxed{\quad\mathsf I(X;L)\le b_n(k)H.\quad}               \tag{1}
~~~

For each answer $l$ let $\mathcal D_l$ be any list of at most $M\ge1$ residues. For every integer $t\ge2$ set $`h_*=(1-b_n(tk))H`$. If $`h_*>0`$, then

~~~math
 \boxed{\displaystyle
  \Pr\{X\in\mathcal D_L\}\le
      \exp\left(-\frac{t-1}{4t}\,
                \frac{(h_*-\ln M)_+^2}{h_*}\right).}                 \tag{2}
~~~

The bounds are uniform in the widths, orders and choices of parity checks. They also apply to a randomized choice of the matrix independent of the word, with the chosen matrix known to the decoder, by conditioning on that choice.

For $1\le k=o(n)$ take $J=\lfloor\log_2(n/(k\ln(n/k)))\rfloor$ in (1). In (2) one may take $t=\lceil\ln(n/k)\rceil$. Thus

~~~math
 \begin{aligned}
 \frac{\mathsf I(X;L)}{H}&\le
              \frac{2\ln2+o(1)}{\ln(n/k)},
 \\ \ln M\le(1-\epsilon)H\quad&\Longrightarrow\quad
 \Pr\{X\in\mathcal D_L\}\le\exp\big(-(\epsilon^2/4-o(1))H\big)
                              \qquad (0<\epsilon\le1\text{ fixed}).
 \end{aligned}                                                       \tag{3}
~~~

In particular the exponent for one guess is at least $(1/4-o(1))H$. There is no requirement that $k$ be smaller than $H$. The leading constant for information is sharp when all orders are allowed. At $x=1$, $p>n$, a single check of the parity of all bits reveals exactly $\ln2$ nats. Here $H=\tfrac12\ln n+O(1)$ by the central binomial coefficient bound for the lower estimate and by adding independent uniform noise on $[0,1]$ and using the Gaussian entropy bound for the upper estimate.

Write $S$ for the log number of distinct ordinary sums. For example, on any sequence with $S=o(n)$ one may give the decoder $\lceil S/\ln2\rceil$ checks, enough bits to encode the answer with an unrestricted map. By the [support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group), $H\ge S/96$. A single guess from these checks succeeds on at most an $\exp(-(1/384-o(1))S)$ fraction of all words. This is a bound on predicting the actual residue. It leaves open the lower bound $S\gg n$ at $n=\lceil\log_2 p\rceil$ and order at least $n$.

## A count at every eligible prime

Put $n=\lceil\log_2p\rceil$, take $x$ of order at least $n$, and fix any binary linear map of rank $k=o(n)$. Set

~~~math
 T=\frac94 n\left(\frac{\ln\ln n}{\ln n}\right)^3,\qquad
 A_l=\left\{\sum_{i\in D} b_i x^i\bmod p:
      b\in\{0,1\}^n,\ \sum_{i\in D} b_i a_i=l\right\}.
~~~

For fixed $0<\epsilon<1$ we get

~~~math
 \boxed{\displaystyle
  2^{-k}\#\{l:\ln|A_l|\le(1-\epsilon)T\}
      \le \exp\big(-(\epsilon^2/4-o(1))T\big).}                       \tag{3a}
~~~

Indeed the [prime scale estimate](adding-random-subset-sums-to-exponentially-many-starting-sets.md#a-formulation-with-only-prime-cycle-parameters) permits $\sigma=\min(\gamma,T/n)$ with $n\sigma\sim T$ in the [largest mass bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass). Use that bound at the last step of the ordering with all $n$ sites and alphabet $`\{0,1\}`$. The set of sites is then deterministic, so the exceptional probability below one excludes failure for every fixed error tolerance at sufficiently large $n$. Hence $H\ge-\ln\max_y\Pr(X=y)\ge(1-o(1))T$. Now (2) with $t=\lceil\ln(n/\max(1,k))\rceil$ has $`h_*\ge(1-o(1))T`$. For each small class take the entire set $A_l$ as its list and elsewhere use the empty list. The label is uniform, and $(h-b)^2/h$ is increasing for $h\ge b\ge0$. This proves (3a).

## Deleting sites from an orbit

Use subscripts for sums restricted to a set of sites. Write $f(A)=\mathsf H(X_A)$ and $i(A)=\mathsf I(X_A;L_A)$. For $0<q\le1$ let $U_q$ retain each site independently with probability $q$. Put

~~~math
   f_q(A)=\mathbb E f(A\cap U_q),\qquad F(q)=f_q(D),\qquad
                  I(q)=\mathbb E i(U_q).
~~~

These are averages of entropies or informations with the selected sites known. Each $f_q$ is increasing, submodular and translation invariant on sets within $D$. For $f$ the marginal at a new site equals the information about its bit in the enlarged sum. Adding independent summands can only reduce it. Translation multiplies the result by a unit. Intersecting with the independent mask and averaging preserves the properties.

For $E\subseteq D$ we will use

~~~math
        f_q(D)-f_q(D\setminus E)\le 4|E|F(q)/n.                       \tag{4}
~~~

Indeed grow the interval of sites one endpoint at a time. The increments $c_j$ of $f_q$ are nonnegative, nonincreasing and depend only on the new length $j$. The sum of increments on the deleted sites bounds the loss from above, by submodularity on the surviving sites. Take $m=\lceil n/2\rceil$ and start with $m$ consecutive sites in increasing order, with the first site uniform among $n-m+1$ choices. Each of those steps has deletion probability at most $2|E|/n$. Continue by adding endpoints until the interval is full. Every later step costs at most $F(q)/m$, and at most $|E|$ are deleted. Averaging proves (4).

## Restricting the observations to a random mask

For $A\subseteq D$ put $`V_A=\mathop{\mathrm{span}}_{\mathbb F_2}\{a_i:i\in A\}`$ and $`E_A=\{i:a_i\notin V_A\}`$. Then

~~~math
                 \mathbb E |E_{U_q}|\le k/q.                         \tag{5}
~~~

For each site the event that its column lies outside the span of the other retained columns is independent of its own retention. Of the retained columns at most $k$ have this property, since they are independent. Compare expected counts among omitted and retained sites to get (5).

Reveal the bits on $E_A$ as additional observations. Their information about $X$ is $f(D)-f(D\setminus E_A)$. Given these bits the remaining mutual information is $i(D\setminus E_A)$. This is at most $i(A)$. Indeed the label on $A$ is uniform on $V_A$ and adding the other surviving sites preserves that marginal law. Its conditional entropy given the sum can only increase, as seen by revealing the other surviving bits as well. Thus (4) and (5) give

~~~math
                  I(q)\ge I(1)-4kH/(nq).                            \tag{6}
~~~

## Two words on the same sites

Fix $A$. Take two independent fair words on $A$ and write their pairs of readings as $(X_A,L_A)$ and $(X'_A,L'_A)$. Let $P$ be the sites where the words differ and $R=A\setminus P$. The four readings determine the sum of the labels. Since the labels are binary, this sum equals

~~~math
                     L_A+L'_A=\sum_{i\in P}a_i
~~~

and has entropy $r_A=(\dim V_A)\ln2$. Hence they have at least $r_A$ information about $P$.

Given $P$, the first word is still uniform. By addition and subtraction, the two primary sums determine and are determined by $X_P,X_R$ of that word, since two is invertible. Given the split, $L_P+L_R$ determines both labels. The entropy of the four readings given this split is therefore

~~~math
       f(P)+f(R)+r_A-\mathsf I(L_P+L_R;X_P,X_R)
~~~

for each split. By independence of the two pieces,

~~~math
 \begin{aligned}
   \mathsf I(L_P+L_R;X_P,X_R)
       &\le i(P)+\mathsf I(L_R\bmod V_P;X_R)
       \\ &\le i(P)+f(R)-f(R\setminus E_P).
 \end{aligned}                                                       \tag{7}
~~~

For the first line, observe $X_R$ first. The independent uniform summand on $V_P$ leaves exactly the quotient information. For the second observation, giving all the bits of $R$ bounds the additional information about $X_P$ by $i(P)$. In the second line the quotient label is a function of the bits in $R\cap E_P$.

The unconditional entropy of the four readings is $2(f(A)+r_A-i(A))$. Combine this with their information about $P$ and (7), then average over $A=U_q$. The sets $P,R$ are disjoint, each with marginal retention $u=q/2$. We obtain

~~~math
    2 I(q)\le 2(F(q)-F(u))+I(u)
                           +\mathbb E[f(R)-f(R\setminus E_P)].        \tag{8}
~~~

To estimate the last term, scan the columns in a fixed order, querying membership in $P$ only when the next column is outside the span of the positive answers so far. The full transcript determines $V_P$ and $E_P$. The set $K$ of positive answers has size at most $k$. Conditional on any transcript, choices at unqueried sites retain their original law. At a negative answer membership in $R$ has probability $u/(1-u)$, at least $u$. The site choices are independent given the transcript, since it specifies only individual query outcomes. Thus $R\setminus E_P$ contains under a coupling a mask of density $u$ on $D\setminus(E_P\cup K)$. By (4) and (5),

~~~math
 \mathbb E[f(R)-f(R\setminus E_P)]
 \le\frac{4F(u)}n(k+k/u)\le\frac{12k}{nq}H .                         \tag{9}
~~~

Sum (8) for $q=2^{-j}$, $0\le j<J$. The left after collecting information terms is $\sum_{j<J}I(2^{-j})+I(1)-I(2^{-J})$. The final positive term $I(2^{-J})$ upon moving it to the right is at most $F(2^{-J})$, absorbed by the entropy difference. Using (6) and (9) gives

~~~math
             J I(1)\le 2H+16(2^J-1)kH/n .
~~~

This proves (1).

## Exponential moments given the checks

Applying an unconditional tail estimate to the pair $(X,L)$ would introduce a term of size $k$ in the entropy. We give a conditional version of the [binary exponential moment argument](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md#entropy-conditional-on-an-endpoint) to keep the scale $H$ even for $k\gg H$.

Choose a subspace $V\le\mathbb F_2^k$ minimizing

~~~math
             |\{i:a_i\notin V\}|+t\dim V .
~~~

Let $E$ be the sites outside $V$, and $A=D\setminus E$. The columns on $A$ span $V$, since otherwise shrinking $V$ would improve the objective. Reveal the bits on $E$ and the label on $A$. This gives the original label and has rank $|E|+\dim V\le tk$ by comparison with the whole space. Once the revealed bits are fixed, their contribution to $X$ is just a translation. By (1),

~~~math
                  h=\mathsf H(X_A\mid L_A)\ge h_* .                  \tag{10}
~~~

For every subspace $W\le V$ at least $t(\dim V-\dim W)$ columns of $A$ are outside $W$, by the same minimization. For any nonnegative weights $d_i$ on $A$ there is consequently a column basis $C\subseteq A$ with

~~~math
                      \sum_{i\in C}d_i\le t^{-1}\sum_{i\in A}d_i.
~~~

Indeed choose the basis greedily in increasing weight order. For almost every threshold $v>0$, the number of chosen columns above $v$ is the codimension in $V$ of the span of columns below $v$. Apply the preceding bound to this span and integrate in $v$.

Fix an attained pair $(y,l)$ of the surviving readings. Put

~~~math
  \mu(y,l)=\Pr(X_A=y\mid L_A=l),\qquad
  q_{ib}=\Pr(B_i=b\mid X_A=y,L_A=l),\qquad
  d_i=\sum_{b=0}^1 q_{ib}\ln(2q_{ib})
~~~

with zero terms omitted. Given $L_A=l$, the bits off any column basis are independent and fair, and determine all the other bits. At the fixed pair they are uniform on a subset of proportion $\mu(y,l)$. Entropy subadditivity on these bits gives $\sum_{i\notin C,\ i\in A}d_i\le-\ln\mu(y,l)$. Use the low weight basis just proved to conclude

~~~math
             \sum_{i\in A}d_i\le-\kappa\ln\mu(y,l),
                  \qquad \kappa=t/(t-1).                             \tag{11}
~~~

Write $Z=(X_A,L_A)$ with joint mass function $p_Z$. For $0<z\le1$ put $G=\mu(Z)^z=(|V|p_Z(Z))^z$, where $|V|$ is the cardinality. We claim

~~~math
        K(z)=\ln\mathbb E G\le-\frac{zh}{1+\kappa z}.                \tag{12}
~~~

For detail, the product entropy inequality bounds
$\mathbb E[G\ln G]-\mathbb E[G]\ln\mathbb E[G]$ by the sum of the expected one-bit entropies of $G$ with all other bits fixed. This follows from the chain rule for relative entropy of the cube law tilted by $G/\mathbb EG$, since conditioning on all other bits only decreases each bit's entropy. For each such term we may use the upper bound $\mathbb E[G\ln(G/c)-G+c]$ with any positive $c$ depending only on the other bits, by minimization at the conditional mean.

Let $Z_i$ omit bit $i$ from the pair and take $c=(|V|p_{Z_i}(Z_i))^z$. Bayes' rule gives $c=G(2q_{iB_i})^z$. On conditioning back on $Z$, the contribution is bounded by

~~~math
           G\left[\sum_b q_{ib}(2q_{ib})^z-1-zd_i\right]
                    \le z^2G d_i.
~~~

For the scalar inequality, put $q_{i0}=(1+v)/2$ and use symmetry to take $0\le v\le1$. The functions $\sum_b q_{ib}(2q_{ib})^z-1$ and $z(1+z)d_i$ agree to first order at zero. The ratio of their second derivatives for $v<1$ is

~~~math
       \frac{(1-v)(1+v)^z+(1+v)(1-v)^z}{2}
                    \le (1-v^2)^z\le1
~~~

by concavity. Integrating proves the inequality, including the endpoint by continuity.

Summing and applying (11) yields $z(1+\kappa z)K'(z)\le K(z)$. Hence $(1+\kappa z)K(z)/z$ is nonincreasing with limit $-h$ at zero, proving (12).

## From moments to predictions

The same moment bound holds with $`h_*`$ in place of $h$ for the original conditional mass $\mu_L(X)$, where $\mu_l(y)=\Pr(X=y\mid L=l)$. Indeed for the refined observations the masses are translates of those in (12), and averaging the conditional laws back to the original label can only decrease the mean sum of their $(1+z)$ powers by convexity. Thus Hölder's inequality in each list and Jensen's inequality over labels give

~~~math
 \ln\Pr(X\in\mathcal D_L)
 \le\frac{z}{1+z}\ln M-\frac{zh_*}{(1+z)(1+\kappa z)}.
~~~

Set $v=z/(1+z)$. For $0<v\le1/2$, $1/(1+\kappa z)\ge1-\kappa v$. Minimize the resulting quadratic at $`v=(h_*-\ln M)_+/(2\kappa h_*)`$, using the trivial estimate for zero. This proves (2). If an additional message from a fixed alphabet of size at most $2^b$ is available, take the union of the lists over its possible values and use (2) with $2^b M$.

There is also a consequence for the actual number of sums. If at least a fraction $\delta$ of the label classes have at most $M$ distinct sums, use their full sets as lists. The labels are uniform, so (2) bounds $\delta$ by the same exponential. For $k=o(n)$ and fixed $0<\epsilon<1$, all but at most an $\exp(-(\epsilon^2/4-o(1))H)$ fraction of classes therefore have more than $\exp((1-\epsilon)H)$ distinct sums.
