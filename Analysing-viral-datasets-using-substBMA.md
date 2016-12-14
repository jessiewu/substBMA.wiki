# Introduction

In this tutorial, we will use the BEAST 2 package
[substBMA](http://github.com/jessiewu/substBMA) to perform a Bayesian
phylogenetic analysis of a human respiratory syncytial virus subgroup A (RSVA)
dataset ([Zlateva et al.,
2005](http://dx.doi.org/10.1128/JVI.79.14.9157-9167.2005)) using Bayesian Model
Averaging to accommodate per-site variation in substitution model and clock
rate.

Be aware that the GUI interface for this model is still under heavy development
and is at this point quite fragile.  Please take care to follow the steps of
this tutorial very closely, as small changes in the order of the steps can
currently have devastating consequences.

It is also the case that the current GUI interface can only produce XMLs appropriate
for analyzing **non-contemporaneous** data sets such as the serially sampled viral
sequences studied in this tutorial.   We are working hard to remedy these issues.

## Background

In usual BEAST phylogenetic analyses, the model for the molecular substitution
process is fixed across each partition (where a partition is a single alignment
with a fixed number of nucleotides).  A certain degree of site-to-site
heterogeneity is permitted in the expected rate of these substitutions (clock
rate) via the invariant sites and Gamma-distributed rate variation mechanisms,
but the model (GTR, HKY, etc and parameters) remains fixed.  The substBMA model, on the other
hand, allows each site to have its own clock rate and *substitution model*.

The prior substBMA places on the substitution model and the clock rate for each site is a
Dirichlet Process prior (DPP). A sample from this prior (constituting a model
specification for each site) can be drawn as follows:

1. The model for the first site (i.e. GTR, HKY, etc and parameters) is chosen
   from a "base distribution".
2. With a certain probability depending on a "concentration parameter", the
   model of the next site is either chosen to be the same as the previous site
   or is itself drawn anew from the base distribution".
3. Step 2 is repeated until a model for all sites is specified.

The prior on the substitution models assigned to each site therefore depends on both
the base distribution and the concentration parameter.

SubstBMA actually offers two different variations on this model: in the first
(the only one currently available via the BEAUti interface) the clock rate and
the substitution model (with parameters) are governed by a single compound DPP.
In the second, the clock rate and substitution model are governed by
independent DPPs.

In either case, the approach substBMA uses allows one to produce a posterior
distribution over the models best associated with each site.

## Software Requirements

In order to proceed, ensure you have the latest version (currently 2.4) of
[BEAST 2](http://beast2.org) installed. To analyze the inference results you'll
also need a recent versions of
[Tracer](http://tree.bio.ed.ac.uk/software/tracer/) and
[R](https://www.r-project.org/).

## Installing the substBMA package

You can easily install this package via BEAUti's built-in package manager. To
do this, follow these steps:

1. Start BEAUti
2. From the *File* menu, select *Manage packages*.
3. Find "substBMA" in the list of packages shown, select it and then click
   _Install/Upgrade_:

[[images/packageManager.png]]

(Note that the actual version of substBMA may differ from the version shown in
the figure.  This is normal.)

Finally, **restart BEAUti**. This is very important. Strange behaviour will
result if you do not restart the program.

# Setting up the analysis using BEAUti

## Loading the Template

From the _File_ menu, select _Template_ and then choose _substBMA_:

[[images/template.png]]

## Loading the data

Once the template is loaded, we can load in our example sequence data. In our
case, this data is an alignment of 35 RSVA G genes, each 629 sites long.  This
is stored in a FASTA file, the first few lines of which look like this:

    >NYCH09@93_1993.0
    ACCTCACCCAGAATCCCCAGCTTGGAATCAGCTTCTCCAATCTGTCCGAAACT...
    >SE05@91_1991.0
    ACCTCACCCAGGATCCCCAGCTTGGAATCAGCTTCTCCAATCTGTCTGAAACT...
    >BE11600@94_1994.0
    ACCTGACCCAGAATCCCCAGCTTGGAATCAGCTTCTTCAATCTGTCTGGAACT...
    >BE15471@97_1997.0
    ACCTGACCCAGAATCCCCAGCTTGAAATCAGCTTCTTCAATCTGTCTGGAACT...

The lines beginning with ">" are labels for the sequences immediately following.  In general
these labels have no special format, but in this file each label has two pieces of information separated by an underscore. The first of these is a unique
ID for the sequence, while the second is the time at which it was sampled
measured in calendar years or fractions thereof. (The ellipses are not in the
file, but are used here to indicate that sequence has been truncated.)

To access this file, first open the *File* menu and select *Set working dir*. Then, from the
submenu that appears, select *substBMA*.
[[images/setWD.png]]
(This step is not required when loading your own data.)

To load the file, open the *File* menu and select *Import alignment*. This will
open a file selection dialog box. The example RSVA sequence data file is named
`rsav.fna`. Assuming you have followed the previous step to set the working
directory, this can be found in the `rsva/` subdirectory of the `examples/`
directory shown when the file selection dialog box appears.

Once this file is loaded, your BEAUti screen should look something like the following:
[[images/dataLoaded.png]]

## Setting up dates

Once the data is loaded, the next step is to specify the times at which the sequences were sampled:

1. Select the "Tip Dates" panel.
2. Check the "use tip dates" checkbox.
3. Click the "Guess" button at the top-right of the panel. This opens a dialog
   that allows sample times to be loaded from a file or inferred (guessed) from
   the sequence labels.
4. Because the times are included as the last element of the
   underscore-delimited double in the header, the default behaviour of using
   everything after the first underscore is fine, so you don't need to change
   anything.

[[images/guessTipDates.png]]

After clicking "OK" you should find that the tip date table is populated with
times that match those in the sequence headers, and that the last column
of the table contains "heights" (times before most recent sample) calculated from the
times:

[[images/tipDates.png]]

## Defining the clock model

Select the "Clock Model" panel.  For this analysis we assume a strict clock.
Since our data is non-contemporaneous, the default behaviour of BEAUti is to
estimate the value of the `clock.rate` parameter.  In substBMA, however, the
clock information is contained in rates generated as part of the Dirichlet
process prior. The `clock.rate` parameter then gives a rate relative to these
values. Estimating this multiplier is statistically impossible, as it has no
impact on our model.

To avoid estimating the `clock.rate` parameter, open the *Mode* menu and
uncheck the "Automatic set clock rate" option:

[[images/ClockNoAuto.png]]

Then, uncheck the estimate checkbox. The Clock Model panel should now look like this:

[[images/ClockModel.png]]

## Adjusting priors

In the "Priors" panel, we can adjust the prior distributions which will be
placed on the various parameters of our model. These include not only the tree prior (by
default a Yule model) and priors on the tree model parameters, but also priors relevant
to the Dirichlet process model used by substBMA. From top to bottom, these
are:

* The Dirichlet process scale parameter `dirichlete.scale`.
* Hyperpriors for the mean and precision parameters `mvn.mean` and
  `mvn.precision` of the multivariate normal used as the base distribution for
  the Dirichlet process prior on the model parameters.
* Hyperpriors for the mean and precision parameters `lnorm.mean` and
  `lnorm.precision` of the lognormal used as the base distribution for the
  Dirichlet process prior on the mean clock rates.

The default substBMA priors are appropriate for RNA virus data sets (for details
refer to the [substBMA paper](http://dx.doi.org/10.1093/molbev/mss258)) so we
will not modify them here.

The default tree prior is not appropriate for our purpose: the Yule model is
not applicable to serially sampled data. Instead, we will use a coalescent model
with a constant population size assumption.  (If we desired, we could also choose
a Bayesian Skyline Plot tree prior and jointly infer population size dynamics, but
this is beyond the scope of this tutorial.)

To change the tree prior, simply open the drop-down menu to the right of
"Tree.t:rsva" and select the "Coalescent Constant Population" prior. By default
the constant population size will be jointly estimated, so an additional entry
giving he default 1/X prior for this parameter will appear once your selection
is made.  The Priors panel should now look like this:

[[images/priors.png]]

## MCMC settings

In the MCMC panel, we can adjust the number of steps to use in the MCMC chain
that will be used to sample from the joint posterior over the tree and
all of the model parameters. In this case, we will use the default of 10
million steps.

This panel also lets us adjust the fraction of sampled states that are written
to the various log files generated by the analysis.  In the case of the
substBMA analysis, there are many such files. These include not only the
standard trace log and treelog, but also files that contain the raw information
which will be used in the post-processing steps outlined below to reconstruct
the posterior distribution over substitution models for each site.

## Saving the analysis specification

At this point we have fully specified our analysis in BEAUti. To actually run
it, we need to save the model to an XML file and then run BEAST on that file.
To save the model, select *Save* from the *File* menu:

[[images/fileSave.png]]

Enter a useful filename.  For this analysis, something like "rsva.xml" would be
appropriate.  BEAUti will automatically append ".xml" to the file name you specify.

# Running the analysis using BEAST

To run the analysis, simply start BEAST 2 in the manner appropriate for your
platform, then select the file you generated in the last section as the input
file. (Refer to the documentation provided at www.beast2.org for detailed
instructions.)

To run to completion, the anlysis we've set up here should take approximately
20 minutes.

**If for some reason you have trouble running BEAST on the computer you are using
for the tutorial or if anything else goes wrong, you can
[download the final log files](rsva_example_results.zip)
and use them to complete the tutorial.**

# Analysing the results

The results of the substBMA analysis consist of the following files:

* `rsva.log` - the "trace" log file, consisting of sampled parameter values,
* `rsva.trees` - the "tree" log file, consisting of Newick representations of sampled trees, and
* `rsva_*.log` - files recording the substitution model and rate variation induced by the DPP.

## Trace log file analysis

The trace or parameter log file contains many of the useful results of a BEAST
analysis. Because it usually includes a wide variety of summary statistics of
the MCMC state, it is also often used to help judge the health of the MCMC
chain as a whole.

We view the results contained in this file using the program
[Tracer](http://tree.bio.ed.ac.uk/software/tracer/). To do this, start Tracer
and then press the "+" button in the top-left hand corner of the window (under
"Trace files"). Select the log file for this analysis (`rsva.log`) from the
file selection dialog box.  The "Traces" table will then be populated with
parameters and summary statistics corresponding to our substBMA analysis.

Of particular importance in our case is the `dpValuable` parameter.  This is
the number of distinct substitution models active for each sampled state of the
MCMC chain. Clicking this parameter, toggling the "Type" to "I" (integer) and
selecting the "Marginal Prob Distribution" panel on the right results in the
following posterior distribution for number of different site models needed
to explain the data:

[[images/tracer.png]]

Note that many of the ESS values are still less than 200 - the arbitrary
threshold for acceptability. If this analysis were part of a serious study you
would want to run the chain for another few million iterations to improve
these. (In BEAST 2, analyses can be resumed - the samples you've already
acquired will not be wasted.) For the purposes of this tutorial, however, these
values are acceptable.

## Viewing the site model posterior

To view the site-specific substitution model distributions inferred under the
substBMA model, we use an [R](http://www.r-project.org)  script which is
distributed along with the package. To use it, we first need to find where
BEAST installs packages on your system.  This is easily done by opening the
BEAUti package manager and clicking the button marked "?" in the bottom-right
corner of the window.  This will bring up a dialog similar to the following:

[[images/packageLocation.png]]

The first directory listed (marked with a red arrow in the figure above) is the
location in which packages are installed on your system.

Now, start R in the manner appropriate for your system. Then, at the command
prompt, enter

    source("PATH_TO_BEAST_PACKAGES/substBMA/scripts/substBMAPlotting.R")

with PATH_TO_BEAST_PACKAGES replaced by the directory we discovered above. (Alternatively,
download the R script directly using [this link](https://raw.githubusercontent.com/jessiewu/substBMA/master/scripts/substBMAPlotting.R), place it in your R working directory and use the command `source("substBMAPlotting.R")`.) Then,
use the `setwd()` command to set the current directory to the location of the
files generated by the substBMA analysis.  Once this is complete, enter the
following command to plot the posterior distribution over site models:

    plotModelPosterior("rsva")

The first argument to this command is the prefix for the log files generated by
the analysis, which is simply the name of the XML file specifying the analysis -
in this case "rsva".  An optional second argument can be used to specify a
plot title different to the default. The resulting distribution is shown below:

[[images/modelPosterior.png]]

It is clear that in this case the GTR model is preferred at the majority of
sites.  This is comparable to the result shown in figure 2 of the substBMA
paper.

## Other results

The analysis we have conducted has generated many other results that we have
not discussed.  The most obvious is perhaps the phylogenetic tree log file
which can be used to investigate the posterior distribution over phylogenetic
trees  (although this is often not of direct interest for viral datasets where
the tree is determined by the vagaries of the phylodynamic process).  What is
often much more interesting are parameters such as the effective population
size. In our case we have a posterior over the single constant population size
parameter, but more sophisticated analyses may also involve posteriors over
time-dependent population size functions (e.g. the Bayesian Skyline Plot
model).  As such analyses are discussed in detail
[elsewhere](http://www.beast2.org/tutorials) we will not describe them further
here.
