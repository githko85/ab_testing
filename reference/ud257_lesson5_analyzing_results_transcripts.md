# Udacity UD257 — Lesson 5: Analyzing Results (English Transcripts)

> **Course:** Udacity UD257 (*A/B Testing by Google*)  
> **Lesson:** 5 — Analyzing Results  
> **Videos:** 28 English transcripts (`1`–`28`)  
> **Source:** `Analyzing_20Results_20Subtitles.zip`

---

## Table of Contents

- **[Overview](#overview)**
  - [1. Introduction](#1-introduction)
- **[Sanity Checks](#sanity-checks)**
  - [2. Sanity Checks](#2-sanity-checks)
  - [3. Choosing Invariants](#3-choosing-invariants)
  - [4. Choosing Invariants Solution](#4-choosing-invariants-solution)
  - [5. Choosing Invariants, Part 2](#5-choosing-invariants-part-2)
  - [6. Choosing Invariants, Part 2 Solution](#6-choosing-invariants-part-2-solution)
  - [7. Checking Invariants](#7-checking-invariants)
  - [8. Checking Invariants Solution](#8-checking-invariants-solution)
  - [9. Checking Invariants, Part 2](#9-checking-invariants-part-2)
  - [10. Checking Invariants, Part 2 Solution](#10-checking-invariants-part-2-solution)
  - [11. Sanity Checking: Wrapup](#11-sanity-checking-wrapup)
- **[Single Metric Evaluation & Gotchas](#single-metric-evaluation--gotchas)**
  - [12. Single Metric: Introduction](#12-single-metric-introduction)
  - [13. Single Metric: Example](#13-single-metric-example)
  - [14. Single Metric: Example Solution](#14-single-metric-example-solution)
  - [15. Single Metric: Gotchas](#15-single-metric-gotchas)
  - [16. Gotchas: Simpson’s Paradox](#16-gotchas-simpsons-paradox)
  - [17. Gotchas: Simpson’s Paradox Solution](#17-gotchas-simpsons-paradox-solution)
- **[Multiple Metrics](#multiple-metrics)**
  - [18. Multiple Metrics: Introduction](#18-multiple-metrics-introduction)
  - [19. Multiple Metrics: Example](#19-multiple-metrics-example)
  - [20. Multiple Metrics: Example Solution](#20-multiple-metrics-example-solution)
  - [21. Multiple Metrics: Example 2](#21-multiple-metrics-example-2)
  - [22. Multiple Metrics: Example 2 Solution](#22-multiple-metrics-example-2-solution)
  - [23. Multiple Metrics: Example 3](#23-multiple-metrics-example-3)
  - [24. Analyzing Multiple Metrics](#24-analyzing-multiple-metrics)
- **[Drawing Conclusions & Course Wrap-Up](#drawing-conclusions--course-wrap-up)**
  - [25. Drawing Conclusions](#25-drawing-conclusions)
  - [26. Gotchas: Changes Over Time](#26-gotchas-changes-over-time)
  - [27. Lessons Learned](#27-lessons-learned)
  - [28. Course Conclusion](#28-course-conclusion)

---

## Overview

### 1. Introduction

Okay. In the lessons up to now, you've figured out what metrics to use to evaluate your change. You've characterized those metrics, you've designed and at least preliminarily sized your experiment. Now that you've run your experiment, something we're not really covering the mechanics of here, you want to see what you can conclude from the data that you've captured. In this lesson, we'll go over how to analyze the results from your experiment, and determine what you can and what you cannot conclude.

We'll start with the sanity checks we've discussed before, and then look at how to handle evaluation, whether you have a single or multiple metrics. Finally, we'll talk about analysis gotchas. As always, remember that running A/B tests is an iterative process. What you'll learn from this lesson may inform the steps that you've done up to now in designing your test as well.

---

## Sanity Checks

### 2. Sanity Checks

Diane, I've got data from my experiment. Can we look at the click-through rate and see whether the change was an improvement?

Hold your horsies, there! Not quite yet. Before we can look at click-through rates to determine what happened in your experiment, first we have to do all those sanity checks in order to ensure that your experiment was run properly.

Hm, what kind of sanity checks?

Well, there are all sorts of things that can go wonky, that could really invalidate your results. For example, maybe something went wrong in the experiment diversion and now your experiment and your control aren't comparable. Or maybe you used some filters and you set up the filter differently in the experiment and the control. Or you set up data capture and your data capture isn't actually capturing the events that you want to look for in your experiment. Or you know I could just kind of keep going.

Remember in lesson three when we talked about counting clicks? Well all those ways that counting clicks can go wrong? We have to test for all of those before you can look at the results of your experiment.

Okay, how do I test for those things?

So do you remember back in lessons three and lessons four when we talked about invariant metrics? You're going to check those. And there are really two main types of checks. The first one is going to be the population sizing metrics, based on your unit of diversion. Now what you're really checking there is that your experiment population and your control populations are actually comparable.

The other check are those actual invariants, those metrics that shouldn't change when you run your experiment. And what you want to do is you want to test that they didn't change. Now, once you've done those sanity checks, then, and only then, should you be doing the more complicated analysis to determine, hey, was my experiment good, was it bad, what's my recommendation going to be?

### 3. Choosing Invariants

The first step to sanity checking our results is choosing a set of invariant metrics. Like Diane mentioned, there are two types of invariant metrics. Population sizing metrics, and any other metrics you don't expect to change. Now, I'm going to describe two experiments and for each one, I want you to think about what metrics should be invariant. That is, what would be the same in the control and experiment group?

In the first experiment, Audacity changes the order of courses in the course list to see how much this affects which courses users eventually enroll in. The unit of diversion is a user ID since users may visit the site multiple times to explore classes before finally enrolling in one. In the second experiment, Audacity changes the infrastructure serving videos hoping to reduce the video load time. This time, the unit of diversion is an event. Now, which of the following metrics would be good invariants?

Number of signed in users, number of cookies, number of events, click-through rate or CTR on the Start Now button. Remember, this button takes the user from the homepage to the course list. Or finally, the time it takes a student to complete a course on average. Check each box if that metric would be a good invariant for that experiment.

### 4. Choosing Invariants Solution

In the first case, the number of signed in users is definitely a good population sizing metric. Since the unit of diversion is the user-id, the signed in users are being randomly assigned to the experiment and control groups. So, you should definitely have roughly the same number of users in each group. Now, number of cookies and number of events are a little more tricky. They're not being directly randomized.

But, they should still be split evenly between the two groups. Unless users in the experiment tend to clear their cookies more often, or visit fewer pages, or something like that. If that's happening,it's probably not a good thing, and it's definitely something you want to know about. So, these are also good population sizing invariants. The click-through rate on the Start Now button is a good invariant metric.

Since users click the Start Now button before they see the course list, the click-through rate on the Start Now button shouldn't be affected by this change. The time taken to complete a course, on the other hand, could be affected by this change. If ordering the courses differently does cause users to enroll in different courses, then that could change how long it takes users to complete the courses they do enroll in. For example, maybe putting easier courses first causes more users to start with easier courses, and then they finish them faster. So, this would not be a good invariant.

In the second case, again, the first three metrics will all be good population sizing invariants. Number of events is good since this is the unit of diversion. So, this is being randomly assigned between the experiment and control groups. Signed in users and cookies are both larger than the unit of diversion, in the sense that one user or one cookie could correspond to multiple events. So, since the events are being randomly assigned, the number of signed in users and cookies shouldn't be different between the two groups either.

The click-through rate of the Start Now button would be a good invariant metric, since users click Start Now before viewing any videos. There could be a learning effect, but you won't catch learning effects if you're diverting by event anyway. The time to get through a class can't be tracked if you're using event-based diversion. Since by the time the user gets through a course, they could have been assigned to both the experiment and the control group multiple times. Even if you could track this, it wouldn't be a good invariant, since load time could affect how long it takes to complete a class.

For example, users could switch tabs if videos load slowly, and end up getting distracted, and taking longer to complete the course.

### 5. Choosing Invariants, Part 2

Now consider invariant metrics for another experiment. This time, Audacity changes the location of the sign in button to see if they can get users to sign in sooner. The sign in button currently appears on the course list page, and if a user who isn't signed in tries to enroll in a course, they are prompted to sign in. But in the experiment group, the sign in button is added to every page, including the home page. The unit of diversion is a cookie, since Audacity wants a consistent experience across the sign-in sign-out boundary.

Again, which metrics would make good invariants? Number of events, click through rate or CTR on the start now button, the probability of a user enrolls in a course. The sign in rate, that is, the rate at which users who are not signed in, complete the sign in process. Or finally, the average load time of the video. Again, check each metric that would be a good invariant for this experiment.

### 6. Choosing Invariants, Part 2 Solution

Number of events would be a good population sizing invariant. Number of cookies and number of signed in users would be good as well, for the same reasons as before. Cookies are being explicitly randomized over. User IDs are typically larger than cookies, in the sense that one user ID can correspond to multiple cookies. So user IDs should be evenly split as well.

And it's more likely that the events could end up unevenly split, but it's not something you're expecting. And it would be good to catch that if it does happen. The click-through rate on the Start Now button would not be a good invariant. By adding a sign-in button to the home page, the experiment could affect how many people click the Start Now button. Maybe fewer people would click the Start Now button if they instead signed in and then went directly to a course they had already started.

The probability that a user enrolls in a course would not be a good invariant either. Users often enroll in courses after signing in, so changing sign in rates could affect enrollment. The sign-in rate would definitely not be a good invariant. This is the exact metric that Audacity is trying to change in this experiment. The video load time would be a good invariant.

No backend changes were made in the experiment, and the user has no control over a load time. So, they can't affect it.

### 7. Checking Invariants

All right, now we'll go through an example of how to actually check an invariant and see whether it's reasonably close between the control and experiment groups. Let's say you run an experiment for two weeks, and your unit of diversion is a cookie. So, the first sanity check you want to do is to see whether the number of cookies in the control group is roughly the same as the number in the experiment group. So you get the number of cookies in each group in each day and the results look like this. This column has the number of cookies in the control group for week one.

This has the number of cookies in the experiment group. And this table is the same numbers but for week two. Now the first thing I'll do is compute the total number of cookies for each group, and see if the overall division looks even. If so, great. If not, then I'll look at the day by day breakdown.

It turns out that the total number of cookies in the control group is 64,454, and the total for the experiment group is 61,818. Now, there are more cookies in the control group than the experiment group. But, the question is, is this within what we expect? Ignoring the day-by-day data for a minute, how would you figure out whether the difference between the total number of cookies in the control and experiment groups is within what you expect? Remember, each cookie is randomly assigned to the control group with probability 0.5, and to the experiment group with probability 0.5.

So, the question is whether it's surprising that out of the total number of cookies, 64,454 were assigned to the control group. Take a few minutes to think about how you would solve this problem and write the steps you would take in plain English. Then share how you would solve the problem on the forums. Again, take a minute to read the post left by the person before you and compare their steps to yours. When you're ready to move on, check this box.

### 8. Checking Invariants Solution

Thanks for sharing your thoughts. I'll go over how I solved the problem next, but there could also be multiple approaches.

### 9. Checking Invariants, Part 2

Here's how I would figure out whether this division of cookies is within what I expected. I have a random event with exactly two outcomes. A cookie gets assigned to either the control or the experiment group. I can think of this as like flipping a fair coin and if the coin comes up heads, I'll put the cookie in the control group. Then I want to know if it's surprising that the coin came up heads 64,454 times.

Does that sound familiar? The number of heads will follow the binomial distribution, so I can construct a binomial confidence interval like in lesson one. The total sample size here is about 120,000, which is definitely enough to assume a normal distribution. So here are the steps I'll take. First, I'll compute the standard deviation of a binomial distribution with probability 0.5 of success, which I'll define as being assigned to the control group.

Then I'll multiply the standard deviation by the z-score of my confidence level to get the margin of error, then I'll compute a confidence interval around 0.5. If the experiment is setup properly, it's very likely that thee observed fraction of successes or cookies in the control group will fall within this confidence interval. And finally, I'll compute thee observed fraction of successes or cookies in the control group and I'll check whether this value falls with in this confidence interval. This is a little different then thee approach in lesson one, where we computed the confidence interval around the observed click-through probability. In that case, we didn't know the true click-through probability.

But here, I know that if the experiment is set up properly, the true probability is 0.5. So, I can compute that confidence interval. The results are the same though. Now, I'll go through these steps for this data. The standard deviation comes to 0.0014.

I'll use a 95% confidence level as usual, so the z-score is 1.96. So the margin of error comes to 0.0027. That means that the confidence interval goes from 0.4973 to 0.5027. So 95% of the time, the observed fraction of cookies should fall within this range. In fact, the fraction of cookies in the control group, which I'll p hat is 0.5104.

Now this is significantly greater than 0.5027, so something about this setup is incorrect. To get a better idea of what could be going wrong, it's a good idea to look at the day by day data again. One good thing to check is whether any particular day stands out as causing the problem or whether it seems to be an overall pattern. First, I'll look at which specific days had more cookies in the control group. It turns out that in 11 out of 14 days, there were more cookies in the control group than the experiment, which is quite high.

I'll also compute the fraction of the cookies that were in the control group each day, there were a few days with 0.53 or higher. And no day obviously stands out as the highest. This points to an overall problem rather than a problem on a specific day. At this point, it's a good idea to talk to the engineers and figure out if something was wrong with the experiment setup. If that doesn't work, you could try slicing.

For example, by country, language or platform to see if one particular slice looks like it's causing the problem or you could check the age of the cookies in each group. Does one group tend to have more new cookies while the other group has older cookies or something like that. Now suppose you run another experiment, this time for seven days with event based diversion. This table shows the number of pageviews in the control and experiment groups each day. The total number of events in the control and experiment groups are these numbers.

Calculate a 95% confidence interval for the fraction of total pageviews in the control group and put your bounds in these boxes to four decimal places. The center of your confidence interval should be 0.5, then calculate the observed fraction of pageviews in the control group and write the answer in this box. Also, to four decimal places. Does this distribution between the control and experiment group pass your sanity check? Select yes or no.

### 10. Checking Invariants, Part 2 Solution

The standard deviation in this case comes to 0.0029. And, that means the margin of error is 0.0056. The confidence interval balance are then 0.4944 and 0.5056. The actual fraction in the control group is 0.5006. Which is within what is expected.

So, this does pass the sanity check. Notice that the actual fraction in the control group wasn't exactly 0.5. And looking at the day by day data again, the number of events in the control and experiment groups wasn't exactly equal on any day. That's expected. And, since the fraction in the control group is within the bounds of the confidence interval, there's no reason to be alarmed.

Since the total numbers pass the sanity check this time, there's no need to dig into the day-by-day data to figure out what's going wrong.

### 11. Sanity Checking: Wrapup

So what happens if one of your sanity checks fails?

Well it's kind of like monopoly. If your sanity checks fail, do not pass go. Do not proceed, go straight to analyzing why your sanity checks fail. You really have to debug and understand what's going on before you can actually analyze your experiment. Because, if you try and move on past that, your conclusions are almost certainly wrong.

Okay, so how do you figure out what went wrong?

Well, there's a couple different avenues that you can try. First, something might have gone wrong technically, and you want to work with your engineers to understand, is there something going on with the experiment infrastructure? Did I get the experiment set up correctly? Is something wrong with experiment diversion? You really want to debug the experiment setup with the engineers.

The second thing that you can try and do is a retrospective analysis. Try and recreate experiment diversion from the data capture, and understand that this is something endemic to what you're trying to do that may be causing the situation. The third thing is, we can try and use those pre and those post periods we talked about earlier in lesson four. Right? If you're in a pre-period, then you can say, did I see the same changes in those invariance in my pre-period?

If I saw them in the pre-period and the experiment, that points to a problem with the experiment infrastructure, the set up, something along those lines. On the other hand, if you see the change only in your experiment but not in the pre-period, that points to something with the experiment itself, maybe the data capture or something along those lines.

Okay, what are the most common reasons you've seen for data not matching up like this?

Well, the most common one that I really see is data capture, especially when you want to capture a new experience that the user is undergoing. Right? And so maybe you just didn't capture it correctly. Maybe the change triggers very rarely, and you capture it correctly in the experiment, but you don't capture quickly in the control, and so you're not comparing like with like. That's probably the most common.

But other reasons could be, the experiment's set up. So, for example, what happens if you have a filter to English only? Maybe you set up for the experiment, but not the control, and now your publishes aren't comparable. More rarely, it could be your infrastructure, or the ex, you know, the experiment system, something along those lines. Maybe there's something going on to really sort of reset cookies, and that's what's sort of screwing things up.

You just have to go through and test all of them.

Okay. And is it ever just a real difference?

It could be, but it's probably not a good thing if it is. For example, there's something in the infrastructure that's going on to cause the cookies to churn. You probably don't want that, your user's probably not having a good experience, and it's not good for the experiment itself. Right? Now the key thing to remember is that all of these comparisons, they're approximations.

So you're not going to get an exactly the same number. It's just going to be approximately the same. The other thing that I get asked a lot is, well, maybe my users are learning over time, maybe it's, you know, users are adapting to the change. Now, the key thing there is that, if there really is a learning effect, then you're going to see not very much change in the beginning, and it's going to be increasing over time. So if you're seeing a big change right from the beginning, it's probably not a learning effect.

Okay. And then if all the sanity checks do pass, then we can analyze the experiment.

Yes. Then you can analyze the experiment.

---

## Single Metric Evaluation & Gotchas

### 12. Single Metric: Introduction

Carey, first let's suppose you have a single evaluation metric, what do you do then?

Well, the goal is to make a business decision about whether your experiment has favorably impacted your metrics. Analytically, that means you want to decide if you've observed a statistically significant result of your experiment. Now, typically we also want to estimate the magnitude and the direction of the change. Then once you have all that information you can make a decision about whether you want to recommend that your business actually launch this experiment.

Let's talk about the first piece. How do you decide if the change was statistically significant?

Well we're really just putting together all the pieces we've talked about earlier. In Lesson 3, we talked about characterizing the metric, understanding how it behaves. And in Lesson 4, we used that information about variability to estimate how long we needed to run the experiment for and size our experiment appropriately. Now we're going to use the results of both of those steps to try to estimate the variability we need to analyze the A B experiment as we talked about at way back at the beginning of the course.

And what if our results are not statistically significant? What do you do then?

Well that's a good time to take a much longer look at your results, especially if you were expecting a really noticeable difference. So for example, you might want to break it down into different platforms, different days of the week. This can not only help you find bugs in your experiment setup, but it might give you a new hypothesis about how people are reacting to the experiment. Now, if this is your first go around, you may also want to try cross checking your results with other methods. For example, you could use the non parametric sign tests that we talked about earlier.

To compare the results to what you got from your parametric hypothesis test.

Sounds good. Now let's go over some examples

### 13. Single Metric: Example

Okay. Let's suppose Audacity runs an experiment where they test changing the color and placement of the Start Now button. Their metric is click-through-rate and they divert by cookie. Their practical significance boundary is .01 and they use an alpha of .05 and a beta of 0.2. Now here are the results of the experiment which was run over seven days.

And the total numbers are on the last row. I won't go over it now, but if you do a sanity check, you'll find that the number of page views is comparable between the two groups. So let's start analyzing. Now, in lesson one, we analyzed a similar experiment, but we measured click-through probability instead of click-through rate, so we could assume a binomial distribution. With click-through rate, like I mentioned in lesson four, the distribution is more likely to be Poisson, which is harder to deal with analytically than the binomial.

So this time, in order to calculate a confidence interval, it's a good idea to estimate the variance empirically. In fact, Audacity already calculated the empirical standard error when they decided what size to use for their experiment. With a sample size of 10,000 page views in each group, they had measured the standard error to be 0.0035. As in lesson four, I can assume that the standard error is proportional to one over the square root of N. However, N here was the sample size of one group, which works well if there's the same size in both groups, as in the estimation of the standard error.

But in our results, there's not the same number of page views in both groups. In this case, I can assume that the standard error is proportional to the square root of 1 over N1 plus 1 over n2, and this did work well if the ends are fairly close. This should also look familiar. It comes up in the formula for pooled standard error in the binomial distribution. So then the standard error for our experiment can be determined using this equation, where the empirical standard error divided by the empirical scaling factor is equal to the standard error for our experiment, divided by the scaling factor for our experiment, which involves the number of page views in both the control and the experiment group for our experiment.

So then the standard error for our experiment comes out to 0.0041. Now we'll replace this table of results with just the total numbers, to make a little more room. Now I'll estimate the difference between the click-through rates and the control and experiment groups by subtracting the control estimated click-through rate from the experiment estimated click-through rate, and this comes out to 0.0300. Then, the margin of error is the standard error times 1.96, which comes to 0.0080. Then, the confidence interval is from 0.0020 to 0.0380.

Based on this, I would recommend launching the experiment. The confidence interval does not include the practical significance boundary of 0.01, meaning I can be confident at a 95% confidence level that the true change is large enough to be worth launching. However, just to double check, let's look at the results of the sign test. To do this, I'll need to bring up the day by day data again. Here, to the clicks columns, I've also added the click through rate, so that's just the clicks divided by the page views for each row.

To do a sign test, I need to know the number of days, which in this case is seven, and I also need to know the number of days with a positive change. So comparing the click through rate in each row, I can see that the experiment group actually had a higher click through rate on all seven days. This certainly looks good for the experiment, but what will be the chance of this happening randomly? If there was no difference, then there would be a 50% chance of a positive change on each day. So the question is if you flip a fair coin seven times, what is the chance it comes up heads seven times?

This is the same calculation I did earlier to do a population count sanity check. Earlier, I used a binomial distribution where each event was a cookie, and the two outcomes were being assigned to the control group or the experiment group. Here, the event is a day, and the two outcomes are a positive change or a negative change, and the probability of each outcome is 50%. The main difference is that here, we cannot assume a normal distribution, since seven days is not enough for the binomial to closely approximate a normal. You can do the calculation by hand using the probability density of the binomial distribution, but there's also an online calculator that you can use which is linked in the instructor's notes.

I'll use the online calculator. First, I'll need to enter the number of successes I observed. I'll define a positive difference, or the experiment group having a higher click-through-rate than the control as a success, so there were seven successes out of seven total days. Then I'll leave the probability at 0.5 and click Calculate Probabilities. The number I'm interested in here is the two-tail P value, which is 0.0156.

That's the probability of observing a result at least this extreme by chance. Since this is less than the chosen alpha of 0.05, the sign test agrees with the hypothesis test, that this result was unlikely to come about by chance. Given this, my recommendation would not change. I would definitely launch the experiment with increased confidence in the experiment results. Now, I want you to do the same analysis for this table of results.

Again, the metric for the experiment was click-through rate, and the practical significance boundary is 0.01, and the alpha is 0.05. These are the results for the first week of the experiment, and these are the results for the second week. I've put the click-through rate instead of the number of clicks in these columns to make the analysis a little easier. You can also find these results in the spreadsheet linked in the instructor's notes. Audacity also empirically estimated that the standard error for the click through rate to be .0062 with a sample size of 5,000 page views in each group.

Like I did, you should both do a sign test on the day by day data and computer confidence interval of the effect size, that is, the difference between the click through rate in the control group and the experiment group. Click the lower and upper balance of your confidence interval in these boxes and the the two tailed p value for your sign test in this box, all to four decimal places. For each test, are the results statistically significant that the alpha equals 0.05 level? Finally, discuss on the forums what recommendation you would give if you saw these results in an experiment you were running. Would you recommend to launch?

Not launch? Dig deeper into something strange looking? Would it be a judgment call that depended on the business strategy? Once you've discussed your thoughts, check this box.

### 14. Single Metric: Example Solution

I'll start by calculating the confidence interval of the effect size for which I'll only need the total numbers. First, I'll calculate the estimated difference, which is the experiment click through rate minus the control click through rate and comes to 0.0116. Next, I'll need to calculate the standard error for the sample size we have. I can do this using the same method as before, assuming that the standard error is proportional to the square root of 1 over n1 plus 1 over n2. This gives that the standard error for this experiment is 0.0026.

To get the margin of error, I'll multiply the standard error by the z score and I get 0.0051. Then the confidence interval goes from 0.0065 to 0.0167. Since the confidence interval does not include zero, these results are statistically significant. That is, it's unlikely that there was no real difference. However, the confidence interval does include the practical significance boundary, meaning that I can't be confident at the 95% level that the size of this effect is something that I care about.

Now to do the sign test, I'll need to look at the day-by-day data again, and I'll count the number of days where the click through rate is higher in the experiment group. I've checked the days where this is true, and it's turned out to be the case for 9 out of 14 days. Putting 9 and 14 into the sign test calculator, and clicking Calculate Probabilities, I get that the two-tailed value is 0.4240. This is pretty likely, and it's definitely not significant at an alpha equals 0.05 level. So the hypothesis test on the effect size showed statistically significant results, but the sign test didn't.

Why could this happen? Well, first off, the sign test has lower power than the effect size test, which is frequently the case for nonparametric tests. That's the price you pay for not making any assumptions. So, this isn't necessarily a red flag, but it's worth digging deeper and seeing if we can figure out what's going on. I'll take a look again at which days showed a positive effect size.

It looks like it was Tuesday, Saturday, Sunday, Monday, Tuesday, Thursday, Friday, Saturday, Sunday. Now these aren't necessarily strange results. But one thing to notice is that all four weekend days were positive. In fact, if you look at the click-through rate in the experiment group on the weekends, it's much higher than the click-through rate on any other day, even the other days that did show a positive change. This suggests that maybe the change has a small effect or no effect during the week, but a larger effect on weekends.

I won't step through calculating the confidence interval for weekdays and weekends separately, but if you do, these are the results you'll get. It looks like the weekdays don't have a statistically significant difference, but the weekends do for at least the difference of 0.036. That's consistent with the hypothesis that the weekends have a large effect and the weekdays have no effect. The signed test results are also consistent with this hypothesis. If there were no effect on weekdays, you would expect half the weekdays to be positive, which is exactly what we see, and all the weekends to be positive, which again, is what we see.

Now, there are two main questions to answer in deciding what recommendation to make for this experiment. The first is whether it's okay that only weekends seem to have improved, and the second is whether the magnitude of the change makes it worth launching. Remember, the practical significance level was 0.01, and the confidence interval for the overall effect included this boundary. The weekend effect was stronger than the practical significance level, but you may want a bigger practical significance level for a change that only affects weekends. Based on this, I would recommend not launching the experiment at this point.

Instead, I would dig deeper into why the change didn't affect weekday visitors. Once I understood that, I might have an idea for how to iterate on the change to help it affect more of the users. If not, then I'd talk to the decision makers about whether a change of this magnitude on weekend traffic is worth launching.

### 15. Single Metric: Gotchas

What do you do when the sign test and the hypothesis test don't agree? Or what if you have significant results on weekends but not on weekdays?

Well, the first thing you want to do as we talked about is take a really critical look about how your feature functions. Is it really operating differently for different subgroups for example on a particular platform. But there are real statistical reasons that you might get counter-intuitive results. One of them that shows off common lane experiments is called Simpson's paradox. What it means is that there's a bunch of different subgroups in your data like user populations.

And within each subgroup, the results are stable but when you aggregate them all together, it's the mix of subgroups that actually drives your result.

That doesn't even sound possible. Can you give me an example?

So the example that most people like was actually a real example about graduate admissions at Berkeley. So what was happening is that in aggregate, if you looked at the number of people who are accepted divided by the number that applied, the rate of women being accepted was statistically significantly lower than men being accepted, which seemed bad. But when you looked at it by department, there were actually departments where women were accepted at a higher rate than men. So how can that be? The answer turned out to be that you had to look at it by department, because the acceptance rates by department were variable, from 6% to as much as 60%.

And what was happening is that more women were applying to the smaller departments that had a very low acceptance rate. So when you aggregated the numbers, ignoring department, you saw women accepted at a lower rate. But if you looked at each department individually, the rates were very comparable between men and women.

Okay, and how does this apply to our experiment?

Well, you can get this happening on our experiment because you have these subgroups like people who use it more on weekdays or people use it more on weekends. And you may find that, for example, new users are correlated with weekend use and you know, experienced users who react differently are correlated with weekday use. And so what sometimes you find in these cases is that what drives the results of your experiment are how many people from each group you get. Within each group, their behavior is stable, you can get a statistically significant result or an insignificant result. But when you add them all together, all the changes in your traffic mix are driving the results.

In a minute, Caroline's going to take you through an example of how that happens when you do an experiment analysis.

### 16. Gotchas: Simpson’s Paradox

Now lets take a look at a simplified version of the Berkley paradox with only two departments. As you can see more men applied to to department A than department B and vice versa for women. Now if I calculate the percentage of men who were accepted to department A I get 62% and if I do the same for women, I get 82%. So acceptance is fairly high and more women are accepted. Now if I do the same for department B I get that the overall acceptance rate is lower but still more women were accepted than men as a percentage of the applicants.

However now let's look at the total numbers of men and women who applied and were accepted across both departments. Overall, a greater percentage of men have been accepted than women. How can this happen? Like Kary said, the explanation is that more women applied to department B, which has a lower acceptance rate. So that a lower percentage of women are accepted overall.

Now the actual Berkeley data was more complicated than this. There were more than two departments, and in some departments men had a higher acceptance rate than women. But not a statistically significant difference, and most departments had a small but significant bias in favor of women. Now, how can this apply to AB testing? Well, you could see the same sort of think happen for click through rate.

Where if you look at your total or aggregate experiment results, then the experiment group has a lower click through rate than the control group. But then if you break it down by new users and experienced users, you see the reverse. How could this happen? Actually, I want you to fill in the numbers. You should be able to use a similar strategy to the Berkeley example.

Once you're done, you can take a minute to think about what those results would mean but while you're coming up with the numbers don't worry too much about how plausible they are. Fill in any numbers such that the click through rate is higher in the experiment group than the control group for both new and experienced users. But overall, the click through rate is lower in the experiment group. You only need to fill in these two rows but if you also want to fill in the total row to help keep track of your work you can do that too.

### 17. Gotchas: Simpson’s Paradox Solution

Here are some numbers that show the pattern I mentioned. To make the pattern easier to see I've added the click-through-rate in parentheses here. By the way, you could also have used the same numbers from the Berkeley example and gotten the similar pattern. So you can see that overall the click-through-rate is lower in the experiment group than in the control group. But, for both new users and experienced users, the click-through-rate is higher in the experiment group.

The new users also have a higher overall click-through-rate than the experienced users, which explains why the click-through-rate is higher in the control group, which had more new users. Now wait a minute, why are there more page views from new users in the control group than in the experiment group? If the assignment to the control in the experiment group is random, then shouldn't the new users be evenly split between the control and experiment? And same for the experienced users. The answer is they probably should be evenly split.

Earlier, you learned it's a good idea to make sure the number of page views is the same in the experiment group and the control group as a sanity check. Checking that breakdown across different slices could also be a good sanity check. The most likely reason you would see a result like this is that something is wrong with your experiment setup. However, it's also possible to get skewed numbers like this, even if your setup is correct, if your change, or experiment, affects new users and experienced users differently. Suppose you're diverting based on user ID and the change makes new users generate fewer page views, for example, they refresh the page less, and experienced users generate more page views.

That explains why there are more page views in the experiment group for experienced users and more page views in the control group for new users. Now when making a recommendation for this experiment it might seem tempting to say that the experiment was a success. After all, it was an improvement for both new users and experienced users. The reason it wasn't an improvement overall is because of the fact that the new users and experienced users weren't split evenly between the experiment and control group. However, you really need to dig deeper and figure out why the page views for new and experienced users are not being split evenly between the two groups.

Whether it's a faulty experiment set up, or something where your change affects new and experienced users differently, you won't be able to make a valid conclusion until you understand what's going on.

---

## Multiple Metrics

### 18. Multiple Metrics: Introduction

What changes when you have multiple evaluation metrics instead of just one?

Well one thing that comes up when you run evaluations of multiple metrics at the same time, is that the more things you test, the more likely you are to see significant differences just by chance. So if you're testing 20 metrics, and you have a 95% confidence level. You would expect to see one case at least that time where you got a result that says it's significant but it's only concurring by chance. So this is a problem, but you're not sunk because it shouldn't be repeatable. That is if you did the same experiment on another day or you divide or just slices or you did some bootstrap analysis, you wouldn't see the same metric showing up as significant differences every time, it should occur randomly.

There's another technique for this called multiple comparisons that adjusts your significance level, so that it accounts for how many metrics or how many different tests you're doing.

All right when would I use that?

One thing a lot of people like to do an experiment frameworks is do automatic detection of differences. So if you're doing exploratory data analysis you can reanalyze your data and make sure the same metric isn't popping up every time and see if the differences are repeatable. But if you want to set up say automatic alerting that tells you, one of my metrics was significantly different on this experiment. You probably want to use multiple comparisons and there's notes for that in the instructor's notes.

### 19. Multiple Metrics: Example

Let's take a look at an experiment that tracks multiple metrics. And suppose that Audacity sometimes prompts students when they miss quizzes, asking if they'd like to contact a coach. And they run an experiment that makes this message appear more frequently. There are a few different metrics they could track here. First, they might track the probability that a student signs up for coaching at any point during the course.

Second, they might track how early in the course students sign up for coaching. So something like the average amount of progress a student makes before enrolling for coaching. If a student never signs up for coaching, their progress might be 100%. Finally, if coaching is priced differently, depending on how early in the course the student signs up, Audacity might track the average price paid per student. If Audacity tracks all three metrics and then does three separate significant tests, with alpha equals 0.05 for each.

Then what is the probability that at least one metric will show a significant difference, given that there is no true difference? In other words, for three metrics, what is the chance of at least one false positive? To make the problem easier, I'll first calculate the probability that there are no false positives. That is FP, for false positive, equals 0. The chance that each individual metric does not show a false positive is 95%.

Now in order for none of the metrics to have a false positive, the first one can't show a false positive, which happens with probability 0.95. And neither can the second, so I need to multiply by 0.95. And the third can't have a false positive either, so I multiply by 0.95 again. So the chance that none of the metrics shows a false positive is 0.95 cubed, which is about 0.857. Then the probability that there is at least one false positive is 1- 0.857.

Which is a 14.3% chance of any false positive. Now I made an assumption in this calculation. When I multiplied the probabilities together, I was assuming that the metrics were independent. In fact, this isn't true here. These three metrics are all related and more likely to move together.

So 14.3% is an overestimate of the probability of a false positive. But assuming independence is an easy way to get a conservative estimate. Now suppose you ran an experiment with ten metrics and you used a 95% confidence level for each metric. Then what would be the probability that any of those metrics would show a false positive? Or what if you still had ten metrics but you used a 99% confidence level for each metric?

Write your answers in these boxes. Each should be a number between 0 and 1, not a percent chance. And you should give each answer to three decimal places. Assume that the ten metrics are independent of each other.

### 20. Multiple Metrics: Example Solution

For three metrics and a confidence level of 95% the answer was one minus 0.95 cubed. In general the overall probability of at least one false positive, which I'll call alpha overall, will be one minus the confidence level for that test, raised to the nth power. The confidence level is equal to one minus the individual alpha. And N is the number of metrics you are measuring. Again, this formula assumes independence.

Thus in the first case the answer is 1 minus 0.95 to the tenth. Which is 0.401. And in the second case, the answer is one minus 0.99 to the tenth. Which is 0.096. So with a 95% confidence level, the overall chance of a false positive is quite large.

Getting close to half, and even the 99% confidence level isn't enough to limit the overall chance of an error to 5% or less. It's closer to 10%. This plot shows the overall alpha. That is, the chance that any metric shows a false first as the number of independent metrics being tested for three different confidence levels. Alpha equals 0.1, 0.05, and 0.01.

For alpha equals 0.01 or 0.05. The over all alpha blows up quickly. By the time you have five metrics with an individual alpha of 0.05. Your overall alphas almost a quarter. One alpha equals 0.01 or 99% confidence level.

The overall the alpha looks more manageable by comparison, but like you just saw if you have ten metrics you have a total false positive rate of almost 105 and that keeps steadily going up as you increase to 20 metrics.

### 21. Multiple Metrics: Example 2

Like you just saw, the main problem with tracking multiple metrics is that a false positive, which should be a rare event, becomes more common as you increase the number of metrics you're measuring. As you might guess, the main way to fix this is to use a higher confidence level for each individual metric in order to bring down the overall probability of a false positive. Exactly what confidence level you use depends on how conservative you want to be. The first method you might think of is to assume that the metrics are independent of each other. Then you can use the same equation that I used earlier to calculate the overall alpha.

But instead, this time you would set the overall alpha to be what you wanted, maybe .05. And then solve for the individual alpha you needed in order to get the overall alpha you're happy with. However, there's a different method that people are more likely to use in practice called the Bonferroni correction. The Bonferroni correction has two main advantages. It's very simple to calculate and it doesn't make any assumptions.

That is, it doesn't assume independence like our method one did. The Bonferroni method is also very conservative. It's guaranteed to give an alpha overall at least as small as you specified. And again, it does this without making any assumptions. Depending on your use case, this might or might not be what you want.

To use the Bonferroni correction, you calculate the individual alpha you should use for each metric by taking the overall alpha you want and dividing by the number of metrics. So if you have N equals three metrics, and you want your overall probability of a false positive to be 0.05 or less than the individual alpha that you would use for the significance test of each metrics. Would be 0.05 divided by 3 or 0.0167. If you want to see a proof of why this method works, see the instructor's notes. The main problem with the Bonferroni correction is that often, you'll be tracking metrics that are correlated and all tend to move at the same time.

In which case, this method is too conservative. In our coaching example from earlier. If users are adopting coaching earlier in the course, it's likely that the probability of adoption is also going up and the price is probably more likely to change also. So, in this case, the Bonferroni method is probably too conservative for Audacity's need. That will lead to them launching fewer experiments than they would like.

Now, suppose Audacity runs an experiment where they update one of the descriptions on the course list. We talked about some metrics that might be good for this experiment in lesson three. They almost certainly want to track the probability of clicking through to the course overview page from the course list. But it's also a good idea to track continued progression down the funnel to catch whether the updated description is misleading. So suppose, Audacity also measures the average time spent reading the course overview page.

The probability of enrolling in the course, given that you reached the course overview page, and the average time spent in the classroom for this course during the first week after enrollment. Now, here is the measured difference as well as the standard error for each metric. You can assume that each metric is normally distributed. Now, which of these metrics showed a statistically significant change? First, determine which metrics showed us statistically significant difference, with the individual alpha for each metric at 0.05.

Next, set your overall alpha to 0.05 and use the Bonferroni correction to calculate the individual alpha. As a reminder, here's how to calculate the individual alpha using the Bonferroni correction. For each method and each metric, check the box if that metric showed a statistically significant difference. Do you think the Bonferroni method is overly conservative here or is it appropriate?

### 22. Multiple Metrics: Example 2 Solution

At a 95% confidence level or an alpha of 0.05, the Z-score is 1.96. I'll multiply this Z-score by each standard error to get the margin of error in each case. Now, for the first case, the margin of error is smaller than the observed difference, which means the confidence interval won't include zero. So, the difference is significant. In the second two cases, the margin of error is also smaller than the magnitude of the observed difference.

So, these changes are significant also. In the last case, the margin of error is wider than the observed difference, so this is not statistically significant. Using the Bonferroni method, I get an individual Z-score of 2.5. It's actually between 2.49 and 2.5, but it's closer to 2.5, so i'll use that. To get this, I divided the overall alpha of .05 by 4, and looked up the result in a Z-score table.

Multiplying this by the standard errors, I get these margins of error. Now, it turns out that each margin of error is now larger than the corresponding difference, so none of these metrics have a significant change using the Bonferroni method. In this case, the Bonferroni method is probably too conservative. If the course description was an improvement, then it makes sense that it could cause more than one of these metrics to move and they're probably more likely to move together.

### 23. Multiple Metrics: Example 3

We just saw an example experiment where three out of four metrics had a statistically significant difference at the alpha = 0.05 level for each metric individually. But when I combined the metrics and tested for significance using the Bonferroni correction, none of the metrics were significant. So how do I actually make a recommendation here? The Bonferroni method is likely to be too conservative, since I expect the metrics to be correlated, but my rigorous results say that the change isn't significant. The rigorous answer here is to use a more sophisticated method than Bonferroni, ideally one that takes into account the fact that the metrics are likely to be correlated.

There's a list of other possible methods in the instructor's notes. There's also another type of strategy here that's different than just choosing an individual alpha, and I'll talk about that in a minute. Ideally, I would have decided what method to use when designing the experiment, and taken that into account when sizing. Practically speaking, this type of situation may come down to a judgment call. If I have a lot of experience running different experiments with these metrics, then I would have a good intuition for whether these results are likely to persist or not.

In this case, I would need to communicate that to the decision makers to make sure they understand the risk. There may also be other factors here such as business strategy. The decision makers may want to launch the change if there are strong, strategical reasons to launch it. Or otherwise they may choose to abandon it, given the uncertainty of the results. Or if it's not urgent, they may want to run another set of experiments that are more adequately powered.

So what's the other strategy that I mentioned a minute ago? Well, the methods we've used up to now try to control the probability that any metric shows a false positive. I've been calling this probability the overall alpha. But it's more commonly called the family wise error rate, or FWER. Another approach is to loosen that and say you're okay with some false positives, even with a high probability, as long as there's not too many.

In this case, you would try to control what is called the false discovery rate, or FDR. The false discovery rate is the number of false positives, that is, the number of times that you reject the null, even when the null was true, divided by the total number of rejections of the null, both valid and invalid. And actually, it's the expected value of this quantity. What the false discovery rate is measuring is, out of all of the rejections of the null, that is, all of the metrics that you declare to have a statistically significant difference. How many of them had a real difference as opposed to how many were false positives?

This really only makes sense if you have a huge number of metrics, say hundreds. So suppose that you have 200 metrics that you're measuring and you capped the false discovery rate at 0.05. What this means is that you're okay with having 5 false positives and 95 true positives in every experiment. The family wise error rate, or the overall alpha in this case, would be one, since you have at least one false positive every time. But the false discovery rate is 0.05.

Since most of the metrics that you're claiming have a significant difference actually do. So if you're trying to detect significant changes across a large number of metrics, then capping the false discovery rate instead of the family wise error rate can be a lot more lenient. See the instructor's notes for more details about controlling the false discovery rate and some methods you can use to do so.

### 24. Analyzing Multiple Metrics

Let's say I've settled on a bunch of metrics. How do I actually make a recommendation?

So especially when you have multiple metrics, it can be a little bit tricky because you have multiple comparisons or things along those lines. Now what you're really hoping for is that related metrics are all going to move in the same direction. For example, if you're measuring both click-through rate and click-through probability, hopefully they'll move in the same direction. Another thing might happen when you have a composite metric for example. RPM which is revenue per thousand queries.

Is composed of both click through rate. As well as cost per clicks and so if you see. RPM of them one direction. Hopefully you can look at click through rate in cost per click to understand why it moved in that direction. Now that said, multiple metrics can be unruly.

Let's say you've decided that reading time on the page or stay time is a good signal. People like your page. But clicks are also a good signal. And so then you might see that when you make a UI change to the page people spend less time reading, but more time clicking. And then you really have to understand how people are reacting to the change because you can't quantitatively evaluate which one is better.

That makes sense. I'm guessing that's why sometimes people want to single overall evaluation criteria, so they can make the decision based on that?

That's right. I think the main question when you try and come up with an OEC, or an overall evaluation criteria, is how do you find a good one? You really need to understand what your company is doing and what the problems are in order to try and come up with saying. Ok well how do I balance for example state time and clicks is it seventy percent and thirty percent. Is it twenty five and seventy-five.

Who knows or maybe. Quite frankly. Clicks is a bad measure for. User experience. On your web site all together.

Right you really have to understand. The thing about an OEC is that it doesn't absolve you of understanding why stay time and clicks are moving in these different directions. What it can be helpful with this balancing long term investment like return visits to the site with short term day to day metrics like increased clicks. You don't want to lose one in pursuing the other one. And so often the best OICs give you a good balance between those two things.

Okay. And how do you come up with one?

Well typically there's a lot of validation in the process but they usually start with some kind of business analysis right so you might

Our company, as a whole, wants to look at 25% revenue plus 75% increase usage of the site. So usually you start from there. And once you have a couple of candidates, you want to actually run a whole bunch of different experiments. And validate how they steer you. You know, are they steering you in the right direction.

Now the downside is you want to make sure that you don't plan so much around what the company thinks should happen with those experiments that you steer yourself in a way that you hide other changes that you weren't expecting.

At Google we didn't up doing a little bit. Bit differently. We actually took hundreds of experiments that we had already run and we had made launch decisions about. And we got all of the decision makers into a room and we gave them all of those experiment results. We didn't tell them what the experiment was testing.

And we didn't give them the actual launch decision. And we made them re-decide based solely on the experiment results whether they would launch change or not. From there we could say ok well. How much did each of you agree with each other and how did you agree with the actual launch decision, and using that we actually re-derived the weights for an OAC. Now for us, we came up with an OAC that way, but whenever we tried using it to make a launch decision everyone sort of look at the OAC and then be like, what were the individual metrics that actually changed.

So we never actually ended up using the OIC to actually make a decision. Now what the sort of tells us is that having an OIC doesn't have to be a formal number. It's really just trying to encapsulate what your company cares about. And how much you're going to be balancing something like stay time and clicks.

---

## Drawing Conclusions & Course Wrap-Up

### 25. Drawing Conclusions

Once I've figured out which metrics have significant changes, what comes next?

Well, now you have to decide what your results do and don't tell you. If you have statistically significant results, then that means that you're unlikely to have zero impact on the user experience. But now the questions come down to A, do you understand the change? And B, do you want to launch the change? Okay, so what if I have a statistically significant change in some metrics but then in others, I don't.

Well, that goes back to A, do you understand the change? And having intuition and experience with lots of other experiments can really help here. For example, maybe you know that for small changes, a change in one metric but no change all the other metrics is perfectly fine. But if you were to see those same results for a big change, that would probably indicate that there's something going wrong.

Okay, and the same question for slices. What if your change has a positive impact on one slice of your users, but then, for another slice, there's no impact or there's a negative impact?

Again, do you understand why? Is it a question about having different users, and how much they like or don't like the change? Have you seen that effect in other experiments? Do you have a bug? These are all possibilities when you have changes in one slice versus another.

Let me give you an example. Bolding, right, we like to basically bold certain words in order to give them emphasis. Now, bolding in like English or German, or those types of alphabets, works really well for providing emphasis. But if you try and bold in Japanese, or Korean, or Chinese, a bolded character is actually really hard to read. And it actually makes it harder for a user to read the word than if it was not bolded.

And so in that situation, you may actually want to want something different for that slice. Maybe use a different color as opposed to doing a bold.

That makes sense. And then, bottom line, how do you decide whether to launch your change or not?

You really have to ask yourself a few questions. One, do I have statistically significant and practically significant results in order to justify the change? The second question is, do I understand what that change has actually done with regards to user experience? And the third one is, is it worth it? Now the key thing to remember is that the end goal is actually making that recommendation that shows your judgment.

It's not about designing the experiment and running it and sizing it properly, and having all of the metric chosen correctly, and all those different things. Those are all signposts towards your end goal of actually making a recommendation. And what's going to be remembered is, did you recommend to launch it or not and was it the right recommendation?

### 26. Gotchas: Changes Over Time

Is it ever a good idea to ramp up your experiment? That is, maybe you start with 1% of your traffic as being diverted to the experiment group, but then you gradually increase that until your feature is fully launched.

Actually, I think it's good practice to always do a ramp-up when you actually want to launch a change. In fact, we do that for all of our launches at Google. The other thing that we do is that we remove all of the filters. So if you're only testing your change on English, for example, you want to test your change during your ramp-up on all users. Because what you want to know is if there's been any incidental impact to unaffected users that you didn't test in the original experiment.

Now, there's one interesting complication or gotcha that we do have to deal with in our ramp-up wherein so that the effect may actually flatten out as you ramp up the change.

Wait, even if the initial effect was statically significant? I thought the point of statistical significance is that your results will be repeatable.

Well, there can be some really simple reasons as to why the effects are not repeatable. For example, there's all sorts of seasonality effects. Students, for example. When students go on summer vacation, the behavior across broad swaths of the Internet changes. And when they come back from vacation, it changes again.

There might be other seasonal effects like holidays. Everyone's heard of Black Friday and Cyber Monday. So shopping behavior can change a lot around the holidays. Now, one way to try and capture these seasonal or event-driven impacts is something that we call a holdback. And the idea is that you launch your change to everyone except for a small holdback, or, basically, a set of users, that don't get the change, and you continue comparing their behavior to the control.

Now, in that case you should see the reverse of the impact that you saw in your experiment. And what you can do is you can track that over time until you're confident that your results are actually repeatable. And that can really help capture a lot of your seasonal or event-driven impacts.

Okay, is there anything else that can cause this disappearing launch effect?

Well, we've talked about this a couple times in the other lessons but there can be a novelty effect or change aversion. Those humans they're so troublesome. They keep changing their behavior, right? But as users discover or adopt or change their adoption of your change, then their behavior can change and therefore the measured effects can change. And this is where a cohort analysis can really be helpful.

Now, another situation that may also happen is that if you have advertisers that have budgets, a lot of times, if you don't control for the budgets properly, the effect can change as you ramp up.

Okay, and how would I catch things like this during the experiment, rather than after the launch has happened and something went wrong?

This is where you get into the more complicated analyses and in the more complicated experiment designs. We had talked in lesson four about using pre- and post-periods. And so if you're really concerned about a learning effect, you probably want to use those pre- and those post-periods, combined with a cohort analysis, to try and understand how your users are basically adapting to the change over time.

### 27. Lessons Learned

Let's wrap up. What are the main things we've learned?

First you need to check. Double check, triple check that your experiment was set up properly. Look at your end variance. Check that your experiment metrics are actually looking sane. Right, you have to check that before you try and do anything else.

And remember you aren't just looking for statistical significance. You're really making a business decision. So what if you have an experiment that statistically significantly improves the experience for 30% of users but it's neutral for everyone else. Do you necessarily want to launch it as it is or do you want to try to make it better. And what if you're in a situation where it improves things for 70% but makes it worse for 30%.

So you actually need to make a decision about whether you want to launch the feature as it is, or if you want to try to fine tune it first.

And you can't actually forget the overall business analysis as well. For example, what's the engineering cost of maintaining the change? Are there customer support or sales issues? Overall what's the opportunity cost if you actually choose to launch the change relative to the rewards you're going to get from from the change or potentially not launching the change? This is all about the judgment call with regards to the user experience and the business.

And ultimately that's what your commission has to be based on.

That makes sense, any other last thoughts?

Well, if you haven't actually tested your change on all traffic, even if it only impacts a small slice, now's a good time to test for that incidental impact.

Yeah and if this is the first experiment you run, especially if it's a really big or important feature, you might want to actually try running a couple of different experiments. Analyzing the results and then seeing how you feel about the results of your first experiment before you decide to launch it.

### 28. Course Conclusion

Congratulations, you finished lesson five. In this lesson we covered the fundamentals of the handling the results of your experiment. Some gotchas for single and multiple metrics. And suggestions for converting significant results into a real business case for your experiments.

This is also the end of the course. We hope you enjoyed it. And we want to hear what you thought. Please go to the forums and tell us what was your favorite part about the course. And do you have any suggestions for what we could improve?

Absolutely and now that you have all the basic pieces try it out on your own. Experiment and see how it works.
