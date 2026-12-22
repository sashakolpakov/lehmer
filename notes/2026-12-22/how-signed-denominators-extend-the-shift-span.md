# How signed denominators extend the shift span

Replacing an ordinary subset sum by a difference of two subset sums changes the longest run at a positive Salem number. Each conjugate on the unit circle adds $(\ln m)/H$ to the span, up to a bounded total error. We count signed runs throughout the range at **every fixed unit** below the measure cutoff. The construction uses only a bounded number of different denominators for an entire run.

## The count and the last shift

Fix an integer $L\ge68$, a nontorsion algebraic unit $\beta$ of degree $d$ with $`0<H=\ln M(\beta)<(\ln2)/L`$, and $`\epsilon>0`$. Consider any reduction $x$ of $\beta$ at an $n$-bit prime $p$ for sufficiently large $n$, and set $m=Ln$. Write $N$ for the field norm. The order of $x$ exceeds $m$ since $`|N(\beta^i-1)|\le 2^d e^{mH}<p`$ for $1\le i\le m$.

Let $\nu$ count conjugates of modulus one and $h=d-\nu$. Let $a$ count archimedean places off the unit circle, so a nonreal pair off the circle counts twice in $h$ and once in $a$. Both the expanding and contracting groups are nonempty since $\beta$ is a unit and $`H>0`$.

Use the signed set

~~~math
          A^\pm=\sum_{i=0}^{m-1}\{0,x^i,-x^i\}.
~~~

Take $T=1$ or any integer $`8n\le T<p`$. For an integer $t\ge0$ let $`G_t^\pm(T)`$ consist of the nonzero $\xi$ in the prime field such that for every integer $0\le j\le t$ and $1\le k\le T$ there exists $`b\in A^\pm\setminus\{0\}`$ with

~~~math
                   \|k\xi x^j b x^i/p\|\le 1/(64mn)
                                \qquad (0\le i\lt m).                 \tag{1}
~~~

The norm signs denote distance to the nearest integer. The denominator $b$ may depend on both $j$ and $k$. The span is $t$, so a run has $t+1$ shifts including zero.

Put

~~~math
   \rho=\frac1{64mnT},\qquad S=m^\nu e^{mH},\qquad
   V=\rho^d e^{-mH},\qquad X=pSV e^{-tH}.
~~~

Assume $pV\ge e^{\epsilon n}$. In particular this holds with a common $`\epsilon>0`$ for $T=1,8n$ by the strict measure inequality. Constants may depend on $\beta,L,\epsilon$ and are uniform in $p,x,T,t$.

**Theorem.** There are constants $`0<c<C`$ such that

~~~math
 \boxed{\begin{aligned}
     X\lt c &\ \Longrightarrow\ G_t^\pm(T)=\varnothing,
     \\ X\ge C &\ \Longrightarrow
         |G_t^\pm(T)|\asymp X(1+\min(t,\ln X))(1+t)^{a-2}.
 \end{aligned}}                                                       \tag{2}
~~~

In particular the last shift attained by any frequency satisfies

~~~math
        \boxed{\displaystyle
          \max\{t:G_t^\pm(T)\ne\varnothing\}
             =\frac{\ln p-d\ln(64mnT)+\nu\ln m}{H}+O(1).}            \tag{3}
~~~

Indeed $\ln X$ starts at $\ln p-d\ln(64mnT)+\nu\ln m$ and decreases by the fixed amount $H$ per step. The uncertainty between the two constants in (2) and rounding to integers cost only $O(1)$ steps. The logarithmic deficits from $(\ln p)/H$ are $((d+h)/H)\ln n+O(1)$ at $T=1$ and $((2d+h)/H)\ln n+O(1)$ at $T=8n$.

### Comparison with ordinary sums

Suppose the two conjugates off the circle are the positive real numbers $e^H$ and $e^{-H}$. For ordinary subset sums the [last shift (9)](consecutive-shifts-of-covered-frequencies.md#the-full-range-at-a-positive-salem-number) is

~~~math
                      \frac{\ln p-d\ln(64mnT)}{H}+O(1).
~~~

Thus the signed set extends the span by $(\nu/H)\ln m+O(1)$. Positivity is used in the ordinary upper bound. At those two embeddings a nonzero ordinary word has magnitudes comparable to $e^{kH}$ and $e^{-iH}$, where $i,k$ are its first and last occupied positions. A signed word need not satisfy the lower bounds. Neither (2) nor (3) uses positive real conjugates.

## The upper bound from two endpoints

Write $O=\mathbb Z[\beta]$, let $N$ be the field norm and write $\bar b$ for reduction. Use the [numerator lattice](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#the-numerator-lattice) $\Lambda$ with $O$-linear quotient map $`\pi:\Lambda\to\mathbb F_p`$ of kernel $O$. Thus $`p|Nw|=[\Lambda:wO]\ge1`$ for nonzero $w\in\Lambda$. At a conjugate $z$ use radii

~~~math
      M_z=\begin{cases}
          m,& |z|=1,
          \\ \max(1,|z|^m),&|z|\ne1,
      \end{cases}
      \qquad R_z=\rho\min(1,|z|^{-m}).
~~~

Products count both members of each complex pair, so $`\prod M_z=S`$ and $`\prod R_z=V`$.

The [reduction of all integer multiples to one denominator](long-progressions-of-covered-frequencies.md#iterating-the-division) applies to signed words at this fixed unit. We give the details. At a fixed shift start with a representation $x^j\xi=\pi(w)/\bar b$ at the original radius $r=1/(64mn)$, with $b$ a signed reading at the unit. At an intermediate radius $r/q$ we have $`|w_z|\ll R_z T/q`$ by the real recurrence and interpolation at the first and last $d$ sites, and $`|b_z|\ll M_z`$ by geometric summation. Initially $q=1$.

For $T\ge8n$ choose a prime $`Z/8<k\le Z`$ with $Z=\min(T,8nq)$ that does not divide $Nb$. Such a prime exists by the [prime product estimate](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#returning-to-a-single-subset-sum) since $`0<|Nb|\le m^d e^{mH}<p`$. Take a representation $\pi(w')/\bar b'$ of $kx^j\xi$ at radius $r$. Then $kb'w-bw'$ belongs to $O$ and has absolute norm at most

~~~math
              O\big((1+k/q)^d m^\nu r^d\big)
                                      =O(m^{-h})=o(1).
~~~

Hence $kb'w=bw'$. As $b$ is invertible modulo $kO$, Bézout gives $w'/k\in\Lambda$ from $b(w'/k)=b'w$ and $k(w'/k)=w'$. This gives the next representation at radius $r/k$. Stop if $Z=T$ and otherwise replace $q$ by $`k>nq`$. Thus for every $j$ the radius can be taken at most $8\rho$. For $T=1$ the initial radius suffices.

Let $`(b_j,w_j)`$ be the resulting pairs. We have

~~~math
    \pi(w_j)=x^j\xi\bar b_j\ne0,\qquad
              |b_{j,z}|\le C_0 M_z,\qquad |w_{j,z}|\le C_0 R_z .
~~~

As in [lifting consecutive shifts](consecutive-shifts-of-covered-frequencies.md#lifting-the-endpoints), $`\beta b_{j+1}w_j-b_j w_{j+1}`$ belongs to $O$ with absolute norm $O(e^H SV)=o(1)$. Thus

~~~math
                         \beta^t b_t w_0=b_0 w_t .                   \tag{4}
~~~

For every place $v$ write $`e_v=1`$ or $2$ for its real dimension, $`z_v`$ for a chosen conjugate and $`\lambda_v=|\ln|z_v||`$. Normalize embedding magnitudes by the bounds $`C_0 M_z,C_0 R_z`$ and raise them to the power $`e_v`$. At each expanding place (4) bounds the product for $`w_0,b_t`$ by $`e^{-t e_v\lambda_v}`$. At each contracting place the product for $`b_0,w_t`$ is at most $`e^{-t e_v\lambda_v}`$. The sums of $`e_v\lambda_v`$ over the two groups are both $H$. At one endpoint, therefore, the product of its $a$ selected values is at most $e^{-tH}$. The other coordinates are bounded by one. This gives $`1/p\le |Nb_j||Nw_j|\ll SV e^{-tH}`$, proving the empty case of (2).

### Counting the possible allocations between the two factors

Set $`A_0=\ln S`$, $`B_0=\ln(pV)`$. For the selected endpoint put each of the $a$ values into a bin $(e^{-k-1},e^{-k}]$ with integer $k\ge0$. Let $u$ be the sum of the denominator indices and $v'$ the sum of the numerator indices. Their sum $l$ satisfies

~~~math
          l\ge tH-a,\qquad u\le A_0+O(1),\qquad v'\le B_0+O(1)
~~~

by the nonzero norm bounds. Both groups contain at least one selected place. For each list of indices the number of endpoint pairs is $O(pSV e^{-l})$ by [norm packing (5)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#a-bound-uniform-in-the-lifted-degree) in the two shrunken boxes. Nonempty boxes absorb the additive ones by the same norm bounds. Each pair at a specified endpoint determines $\xi$.

For $X\ge C$ the number of choices of $u$ at fixed $l$ is

~~~math
                  O(1+\min(l,\ln X)),
~~~

since $0\le u\le l$ and $`l-B_0-O(1)\le u\le A_0+O(1)`$, with $`A_0+B_0-tH=\ln X`$. At fixed $u,v'$ there are $O((1+l)^{a-2})$ lists by weak composition within each group. Summing over $l\ge\max(0,\lceil tH-a\rceil)$ gives the upper bound of (2) by the exponential decay in $l$.

## Dividing the shift span among the embeddings

Suppose $X\ge C$ and put

~~~math
              l=tH,\qquad G=\ln X=A_0+B_0-l .
~~~

Both $`A_0,B_0`$ are comparable to $n$. Fix a constant $`\delta>0`$ small enough that $`A_0,B_0\ge4\delta(A_0+B_0)`$ for all large $n$. Take

~~~math
     s=\frac{A_0 l}{A_0+B_0}+j,\qquad
              0\le j\le\lfloor\delta\min(l,G)\rfloor,\quad j\in\mathbb Z .
~~~

These choices satisfy $s,l-s\ge3\delta l$ and $`A_0-s,B_0-l+s\ge3\delta G`$. We use $s$ to prescribe how much of the decay occurs in the denominator. In each group of places choose real numbers $`\Delta_v`$ with

~~~math
 \begin{aligned}
       \sum_{|z_v|>1}e_v\Delta_v
              &=\sum_{|z_v|\lt1}e_v\Delta_v=s,
       \\ \delta t\lambda_v&\le \Delta_v\le(1-\delta)t\lambda_v
                                         \qquad (|z_v|\ne1).
 \end{aligned}                                                       \tag{5}
~~~

Start with $`(s/H)\lambda_v`$. In each group leave one place for adjustment. At every other place add an independent integer from $0$ through $`\lfloor c_1 t\rfloor`$. Subtract the weighted sum of these additions divided by the remaining multiplicity at the adjustment place. For sufficiently small fixed $`c_1>0`$ the bounds in (5) hold, since all $`\lambda_v`$ in these groups are positive and fixed. This also covers $t=0$ with all choices zero.

The number of lists is comparable to

~~~math
                   (1+\min(t,G))(1+t)^{a-2}.                        \tag{6}
~~~

Only a bounded number of lists lie within any fixed distance of a given list. Indeed (5) determines $s$, which has spacing one, and the remaining choices at fixed $s$ have spacing one.

For each list choose embedding radii $`F_v`$ for denominators and $`J_v`$ for numerators by

~~~math
 \begin{array}{c|cc}
                 &F_v&J_v
     \\ |z_v|>1      &M_{z_v}&R_{z_v}\,e^{-t\lambda_v+\Delta_v}
     \\ |z_v|\lt1    &M_{z_v}\,e^{-\Delta_v}&R_{z_v}
     \\ |z_v|=1      &M_{z_v}&R_{z_v}
 \end{array}
~~~

The corresponding products are

~~~math
      S_s=\prod_v F_v^{e_v}=S e^{-s},\qquad
      V_s=\prod_v J_v^{e_v}=V e^{-l+s},\qquad
                     S_s pV_s=X .                                   \tag{7}
~~~

Both $`S_s`$ and $`pV_s`$ are at least $e^{3\delta G}$, and $`\ln S_s\le G`$.

### A bounded list of multipliers

Define $`q_v=-\Delta_v`$ at expanding places, $`q_v=\Delta_v`$ at contracting ones and $`q_v=0`$ at the other places. By (5), $`\sum_v e_v q_v=0`$. Take the finite grid $\theta=i/k$ for $0\le i\le k$, $k=\lceil1/\delta\rceil$.

For each grid point there exists $`u_\theta\in O\setminus\{0\}`$ with

~~~math
                       |u_{\theta,v}|\le C_2 e^{\theta q_v}.
~~~

Indeed the radii on the right give a box of fixed volume proportional to $`C_2^d`$. For $`C_2`$ large enough a box of half these radii has volume greater than the covolume of $O$. Subtract two points congruent modulo $O$ in the smaller box. In particular $`|Nu_\theta|\le C_2^d`$, so all these multipliers reduce to nonzero residues. We can take $`u_0=1`$.

The closed intervals $[(1-\delta)\theta,(1-\delta)\theta+\delta]$ cover $[0,1]$, since the mesh of their left endpoints is $(1-\delta)/k\le\delta$. For $0\le j\le t$ choose $\theta$ whose interval contains $j/t$, using zero if $t=0$. Then

~~~math
       |u_{\theta,v}|F_v\le C_2 M_{z_v},\qquad
            |z_v|^j |u_{\theta,v}|J_v\le C_2 R_{z_v}.                \tag{8}
~~~

The first inequality holds for every grid point. For the second at expanding places it suffices that $`(1-\theta)\Delta_v\le(t-j)\lambda_v`$. At contracting places we need $`\theta\Delta_v\le j\lambda_v`$. Both follow from the interval choice and (5).

## Producing actual signed words

For a fixed list in (5) there are $`\gg S_s`$ distinct $b\in O$ with

~~~math
          |b_v|\asymp F_v\quad\text{for every }v,\qquad
               u_\theta b\in Y-Y\quad\text{for every }\theta,        \tag{9}
~~~

where $Y$ is the ordinary binary set at $\beta$ of width $m$. The [binary count](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#a-matching-lower-bound-at-every-fixed-polynomial) gives $`|Y|\gg S`$, and the geometric series gives radii $`O(M_{z_v})`$ for $Y$.

First choose all $b\in O$ with $`|b_v|\le F_v`$. There are $`\gg S_s`$ choices by averaging translates of the box of half the radii and subtracting one of the resulting lattice points, since $`S_s`$ is sufficiently large. Independently for each grid point choose a uniform $`a_\theta`$ among the elements of $O$ with radii at most $`C_3 M_{z_v}`$, for sufficiently large fixed $`C_3`$. By (8) the box contains every $`y-u_\theta b`$ with $y\in Y$. It has $O(S)$ points by norm packing. Therefore $`a_\theta+u_\theta b\in Y`$ with probability bounded below by a positive constant for each candidate and grid point. The grid size is fixed. There is a realization with $`\gg S_s`$ candidates passing every test. Subtract one of them from the others. Their distinct differences have radii at most $`2F_v`$ and satisfy all the signed conditions. The number with some $`|b_v|<c_4 F_v`$ is $`O(1+c_4 S_s)`$ by norm packing, so (9) follows for small enough $`c_4`$ and large enough $C$ in (2).

### Choosing the numerators and removing coincidences

Choose a box of numerators in $\Lambda$ with each coordinate in a real interval or complex disk of radius $`\kappa J_v`$ centered at $`2\kappa J_v`$ on the real axis. Thus $`|w_v|\asymp J_v`$. Choose $`\kappa>0`$ so small that every vector with embedding bounds $`3\kappa C_2 R_{z_v}`$ has all its first $m$ real phase values of magnitude at most $\rho$. This is possible by the interpolation formula in the numerator lattice argument. For each $j$, (8) therefore gives those phase bounds for $`\beta^j u_\theta w`$ at the selected grid point. Also $\pi(w)\ne0$ by the norm bound on $O$ since $`\prod_v J_v^{e_v}\le V\to0`$. All denominators in (9) have $`0<|Nb|\ll S_s\le S=o(p)`$.

The [coprime pair count](consecutive-shifts-of-covered-frequencies.md#coprime-representations-uniformly-in-the-length) gives $`\gg S_s pV_s`$ pairs with $bO+(pw)O=O$. Here are the details for these boxes. For a fixed large cutoff $`Y_0`$ take $D$ to be the product of primes up to $`Y_0`$ and impose $pw\equiv1\bmod DO$. Its solutions form one coset of $D\Lambda$. The translated numerator box contains $`\gg pV_s/D^d`$ such points once $`pV_s`$ is sufficiently large in terms of $D$. In fact after scaling by the radii $`\kappa J_v`$ the lattice has covolume comparable to $`1/(pV_s)`$. A short nonzero vector and its first $d-1$ further multiples by $\beta$ span a sublattice with basis lengths $`O((pV_s)^{-1/d})`$ by volume pigeonholing. Rounding to the coset near the box center and taking independent integer steps in this basis multiplied by $D$ gives the count with constant independent of $`Y_0`$.

For a maximal ideal $\mathfrak q$ of index $f$ over a prime above the cutoff and different from $p$, at most $`O(S_s/f)`$ denominators lie in $\mathfrak q$ by norm packing. Within the chosen coset, differences between numerators with $pw\in\mathfrak q$ have nonzero absolute norms at least $D^d f/p$ when distinct. Indeed for such a difference $Du$ the lattice $uO$ lies in the kernel of the surjection $\Lambda\to O/\mathfrak q$ given by multiplication by $p$. The numerator count under this restriction is $`O(1+pV_s/(D^d f))`$. As $`|Nb|\asymp S_s`$, each denominator belongs to $`O(1+\ln S_s)`$ maximal ideals and none above $p$. Summing these bounds removes at most

~~~math
         O\left(S_s(1+\ln S_s)+\frac{S_s pV_s}{D^d}
                                    \sum_{k>Y_0}\frac{d}{k^2}\right).
~~~

Choose $`Y_0`$ first. Then take $C$ in (2) large enough for $`pV_s\ge e^{3\delta G}`$ to dominate any required fixed multiple of $`1+\ln S_s\le1+G`$. This proves the coprime count.

Each pair gives $\xi=\pi(w)/\bar b$ satisfying (1). Indeed at shift $j$ use the signed denominator $`\overline{u_\theta b}`$ from (9). Multiplication by $x^j\xi$ gives $`\pi(\beta^j u_\theta w)`$, aligned at radius $\rho$. This suffices simultaneously for $1\le k\le T$.

Across all lists, two pairs giving the same frequency satisfy $b'w-bw'\in O$ with absolute norm $O(SV)=o(1)$. Thus $b'w=bw'$ and coprimality gives $b'/b=w'/w$ a unit of $O$. At expanding places $`|b_v|\asymp M_{z_v}`$ independently of the list. At contracting places $`|w_v|\asymp R_{z_v}`$ independently of the list. At neutral places both comparisons hold. Consequently the unit belongs to a fixed bounded box in every embedding, giving only finitely many choices. For any given pair, its coordinate sizes determine the list in (5) up to bounded errors, using the denominator at contracting places and the numerator at expanding places. Thus each frequency occurs with bounded multiplicity by the spacing after (6).

Each list contributes $\gg X$ pairs by (7). Combining with (6) proves the lower bound in (2).
