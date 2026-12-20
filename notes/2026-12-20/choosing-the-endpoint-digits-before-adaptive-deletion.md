# Choosing the endpoint digits before adaptive deletion

Let $A$ be the binary subset sums of any list $x_1,\ldots,x_n$ in an abelian group, and put

~~~math
    g_m=\ln\frac{|(m+1)A|}{|mA|},\qquad
    0\le c\lt a\le m/2,\qquad I=[a,m-a]\cap\mathbb Z,\qquad s=m-2a+1 .
~~~

All caps and thresholds are integers. We will choose one representative per sum. The **tag** of a representative records the set $T$ of positions in $I$ and every digit outside $T$. The entire tag can be given to an adaptive reading policy before it reads a single interior digit.

There is also freedom to favor particular positions or particular ends of their digit intervals. We use this freedom at every cap, with the choices fixed before selecting the representatives.

## Choosing the objective

Give position $i$ cap $`m_i\in\{m,m+1\}`$. Choose thresholds $0\le l_i,r_i\le c$ and attach the following two numbers to its digit $u_i$,

~~~math
    d_i^-(u)=\min(l_i,u_i),\qquad
    d_i^+(u)=\min(r_i,m_i-u_i).
~~~

Among the representatives of each sum maximize **any** fixed real function of these $2n$ numbers that is nondecreasing in each argument. Break ties by maximizing $w\cdot u$ with rationally independent coefficients. For example, setting $r_i=0$ permits a reward for distance from zero alone, up to $l_i$. One can also reward the simultaneous attainment of any prescribed collection of lower bounds on the two distances. Setting all thresholds to zero gives the usual linear score.

Use the interior alphabet $I_i=[a,m_i-a]\cap\mathbb Z$. For exterior digits record the actual digit below $a$ and its distance from the upper end above $m_i-a$, distinguishing the two ends. This encodes exactly the exterior digits at any specified caps and gives common tags across caps.

Let $R_m$ denote the representatives at common cap $m$ and $U$ a uniform member of $R_m$. Define

~~~math
       K=\left\lfloor\frac{\ln|(a-c)A|}{\ln(a-c+1)}\right\rfloor,
                  \qquad G=K\ln(1+1/s).
~~~

One may replace $K$ by any larger integer. At all the caps considered every tag in use has $|T|\le K$. Indeed the box with digits $0,\ldots,a-c$ on $T$ and zero elsewhere is injective. A nonzero difference of two equal readings could be added to or subtracted from the representative while preserving all clipped distances, and one sign improves the tie breaker.

Suppose some caps decrease by one. Subtract zero or one there in **any** way preserving the tag. This preserves all clipped distances of the chosen input. For any competitor at the lower caps, adding back the same bits cannot decrease any clipped distance. Its linear advantage, if needed to break a tie, is unchanged. Consequently every such deletion produces a chosen representative. No assertion about arbitrary changes of tag is needed.

## Reading the tag first

Given the tag, read the positions of $T$ in any order chosen successively from the tag and previously read values. At step $j$ let $q_j$ be the smallest conditional probability of any symbol of $I$ at the position then read. Put $q_j=0$ for $j>|T|$. Then

~~~math
    \boxed{\displaystyle
       0\le K-s\sum_{j=1}^n\mathbb E q_j
                    \le(K+s+1)(1-e^{g_m-G}).}                         \tag{1}
~~~

Indeed every deletion function in the [adaptive proof (3)–(5)](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#a-deletion-depending-on-earlier-outputs) has increments supported on $I$. At cap $m+1$ an input below $a$ stays fixed, an input above $m+1-a$ decreases by one and every interior input remains interior. The output tag is therefore known from the input before any of these functions need to be chosen. Conversely the output tag determines all the exterior inputs. Every input tag in use occurs at the lower cap by survival under deletion.

For clarity, choose a least likely symbol $b_j$ after the current history. If $H$ previous outputs equaled their own selected symbols, put

~~~math
   \theta=\frac{s+1}{s+1+K+sH-(j-1)},\qquad
   f(z+1)-f(z)=\frac{1-\theta}{s}1_{z\in I}+\theta1_{z=b_j},
                  \qquad f(0)=0 .
~~~

Delete one with probability $f$ of the input digit. These are valid probabilities since $j-1\le K$. Give each upper representative mass one. At a fixed output the mass received is at most the product of $1+f(z+1)-f(z)$ along its interior path, by summing even over absent sources. After $j$ steps this product is

~~~math
           (1+1/s)^j\frac{s+1+K+sH_j-j}{s+1+K},
~~~

where $H_j$ is the updated count. This follows by multiplication. The expression increases weakly with $j\le K$ at fixed $H_j$, so replace the final $j=|T|$ by $K$. Taking expectations and using $\mathbb E H_{|T|}=\sum_j\mathbb E q_j$ proves (1).

## Lines within one tag

For a tag $\tau$ in use let $S_\tau\subseteq I^T$ consist of its possible interior words at cap $m$. Conditional on $\tau$, the word is uniform on $S_\tau$. Call an interior position full if all $s$ replacements at just that position remain in $S_\tau$. Write $F(U)$ for the number of full positions and $L(U)=|T|-F(U)$. For $K>0$,

~~~math
          \boxed{\displaystyle
             e^{g_m}-1\le\frac{e^G-1}{K}\,\mathbb E F(U).}             \tag{2}
~~~

To see this, apply the [cap interpolation for full lines](full-coordinate-lines-through-a-representative-of-a-sum.md#varying-all-the-caps) separately inside each tag. Here are the details for the restricted alphabets. Write $d=|T|$. Raise the caps on $S\subseteq T$ by one and keep only this tag. Exterior caps can be left unchanged for the moment. At an interior position with the higher cap, any deletion into $I$ is allowed. Thus a line of $h$ lower symbols in $b$ consecutive runs has at most

~~~math
                  h-b+1_{a\text{ present}}+1_{m-a\text{ present}}
~~~

upper symbols. Each internal upper symbol needs both adjacent lower symbols, while the two extremes need just the corresponding endpoint. The increase is at most zero unless both lines are full, when it is one.

Include each active position in $S$ independently with probability $t$, and let $V(t)$ be the expected number of representatives in the tag. Its derivative is the sum over positions of the expected increase from raising that cap, with all other caps sampled. The preceding line bound controls each increase by the number of full lower words at that position divided by $s$, and also by the number of full upper words divided by $s+1$. Multiplying by $s+t=(1-t)s+t(s+1)$ gives

~~~math
          (s+t)V'(t)\le
          \mathbb E_S\sum_{v\text{ in the tag at }S} F_S(v),
~~~

where $F_S$ counts full lines in the current alphabets. Delete on $S$ with increments $1_I/s$. Every full line stays full, because any desired lower symbol on it can be lifted within the expanded alphabet and deleted back, keeping the other deletions fixed. The incoming mass at any lower word is at most $(1+1/s)^{|S|}$. Thus the right side is at most

~~~math
                 (1+t/s)^d\sum_{u\text{ in the tag at }m}F(u).
~~~

Integrating bounds $V(1)-V(0)$ by $((1+1/s)^d-1)/d$ times the sum for $d>0$. For $d=0$ the difference is zero. Raising the exterior caps as well cannot increase the count since deleting back on those positions is forced and injective within the tag. The coefficient increases weakly in $d$, so summing with $d\le K$ proves (2).

## Conditioning on all other digits of a block

Choose a nonempty block $J\subseteq T$ from the tag, and write $j=|J|$. Given the tag and all digits outside $J$, let $P_J$ be the conditional law inside the block. Write $L_J$ for the number of nonfull positions in $J$ at the sampled word. With $H$ denoting entropy in nats,

~~~math
 \begin{aligned}
   d_{\rm TV}(P_J,\mathop{\mathrm{Unif}}(I^J))
       &\le \mathbb E[L_J\mid\tau,U_{T\setminus J}],
   \\ j\ln s-H(P_J)
       &\le (\ln s)\,\mathbb E[L_J\mid\tau,U_{T\setminus J}].
 \end{aligned} \tag{3}
~~~

For the first bound visit the block in a fixed order, drawing an independent uniform symbol at each visit. Replace the current symbol by the draw if its line is full and otherwise leave it alone. Each update preserves $P_J$ since the conditional law on a full line is uniform and fullness is constant on that line. The probability of skipping any replacement is at most the sum of the conditional nonfull probabilities. This couples the final word to the independent draws. For the entropy bound use the chain rule and further condition each symbol on all the others. A full line gives entropy $\ln s$.

Take an integer $t$ with $0\le 2t<s$ and put $I_t=[a+t,m-a-t]\cap\mathbb Z$. If the conditional support misses even one tuple in $I_t^J$, it misses at least $(t+1)^j$ tuples of $I^J$. Indeed a missing word has a better competitor obtained by adding a fixed integer relation. Vary each digit of the missing tuple by zero through $t$ steps, choosing the direction toward the midpoint of the **competitor's** digit interval from its current digit. The original digits stay in $I$ with both clipped distances unchanged. The competitor stays feasible and neither of its clipped distances decreases, since the distance to the opposite endpoint started at least $m/2$ and $m/2-t\ge c$. Its linear advantage in the event of a tie is unchanged. All these tuples are still missing.

As $P_J$ is uniform on its support, its total variation distance is exactly the missing proportion. Hence for any tag-dependent disjoint family of blocks of sizes at most $r$, the expected number with a missing tuple in $I_t^J$ after conditioning on all other digits is at most

~~~math
                   \left(\frac{s}{t+1}\right)^r\mathbb E L(U).        \tag{4}
~~~

The family can depend on the full exterior word. It cannot be selected by inspecting the as yet unconditioned digits inside its blocks.

## A simultaneous statement for every small set of positions

For each tag form the family of nonempty $J\subseteq T$ of size at most $r$ such that the projection of $S_\tau$ onto $J$ misses some member of $I_t^J$. Choose a maximal disjoint subfamily by a fixed rule and let $W$ be its union. Every chosen block still misses a tuple after conditioning on its complement, so (4) gives

~~~math
          \mathbb E|W|\le r\left(\frac{s}{t+1}\right)^r\mathbb E L(U).
                                                                        \tag{5}
~~~

For $C=T\setminus W$, **every** set $J\subseteq C$ of size at most $r$ admits all tuples of $I_t^J$ in the projection. This follows from maximality. The completions may depend on the tuple.

In particular for every such $J$ the following box on $C$ maps injectively to the group,

~~~math
     \boxed{\displaystyle
         0\le v_i\le
             \begin{cases}
               m-a-t-c & i\in J,
               \\ a-c     & i\in C\setminus J .
             \end{cases}}                                             \tag{6}
~~~

Indeed a nonzero difference $\lambda$ between equal readings, extended by zero off $C$, can be oriented with $w\cdot\lambda>0$. For each $i\in J$ choose a digit in $I_t$ whose translate by $\lambda_i$ lies in $[c,m-c]$. The bound in (6) guarantees this is possible. Complete these digits to an actual representative in the tag. At every other active position the change is at most $a-c$, so adding $\lambda$ preserves all clipped distances. This improves the tie breaker, a contradiction. The same set $C$ works for all $J$.

## At a nearly maximal step

For an $n$-bit prime $p$ take $m\to\infty$, $\ln m=o(n)$, $D=\ln p/\ln m$ and $B=D/m=O(1)$. Take $a=\lfloor m/\ln m\rfloor$, $c\le a/2$ and $K=\lfloor\ln p/\ln(a-c+1)\rfloor$. If $g_m\ge(1-\delta)B$ with $0\le\delta\le1$, set

~~~math
                  \eta=\delta+\frac{\ln\ln m}{\ln m}.
~~~

Then $K\sim D$, $G\le B(1+O(\eta))$, and (2) gives

~~~math
         \mathbb E(K-|T|)+\mathbb E L(U)
                    =K-\mathbb E F(U)\ll D\eta.                       \tag{7}
~~~

Indeed $e^G-1\asymp B$ and $e^G-e^{g_m}\ll B\eta$, also when $B$ tends to zero. Constants can depend on the bound for $B$.

When $\delta\to0$, take any positive integers $r\le D/2$ with $r=o(\ln(1/\eta))$. One can choose $t=o(m)$ with $r\eta(s/(t+1))^r=o(1)$, for instance $t=\lfloor s\eta^{1/(2r)}\rfloor$. Thus with probability tending to one the same tag supplies $|C|=(1+o(1))D$ positions in (6), with the larger cap $(1-o(1))m$ on **any** $r$ of them. For a uniformly chosen $r$-subset of $T$ given a tag with $|T|\ge D/2$, averaging (3) gives mean total variation at most $O(r\eta)$ and mean conditional entropy deficit at most $O(r\eta\ln s)$, where the averages also include the tag and the other digits. These last estimates only require $r\le D/2$.

## Increasing the base cap

Still assuming $\delta\to0$, choose an integer $b\ge a$ with $s'=m-2b+1\gg m$. Refine the tag by retaining only the positions $T'$ in $[b,m-b]$ and revealing the other digits. Then

~~~math
              |T'|=(s'/s+o(1))D
                     \qquad\text{with probability tending to one.}
~~~

Indeed, writing $d=|T|$ and $z=s'/s$, expand $(|T'|-zd)^2$ as a sum over single positions and pairs. Given the original tag the diagonal terms cost at most $d$. Under independent uniform digits each off-diagonal term has mean zero. By (3) its actual mean in absolute value is bounded by twice the conditional expected number of nonfull positions in that pair, first conditioning on all other digits and then averaging. Hence

~~~math
           \mathbb E(|T'|-zd)^2\le K+4K\mathbb E L(U)=o(D^2).
~~~

Every full line at a retained position stays full within the narrower alphabet. In particular the new count of nonfull positions is at most $L(U)$. The proof from (3) through (6) applies unchanged with this refined tag and $b,s'$ in place of $a,s$. Taking $t=\lfloor s'\eta^{1/(2r)}\rfloor$ gives, with probability tending to one, a common set of $(1-2b/m+o(1))D$ positions with injective cap $b-c$ throughout and cap $m-b-t-c$ on **any** $r$ of them. Here $r\le D/2$, $r=o(\ln(1/\eta))$, and if necessary one takes at most the size of the common set. In particular $b/m$ can tend to zero arbitrarily slowly while retaining $(1+o(1))D$ positions.

The conclusions are uniform in the allowed objectives. They are necessary conditions for a nearly maximal increment. They do not establish a uniform saving.
