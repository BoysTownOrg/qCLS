# qCLS User Manual

*Revised 12 August 2026. Source text for `qCLS_User_Manual.pdf`;
edit here, then regenerate.*

qCLS is a categorical-loudness-scaling (CLS) test designed to efficiently
measure loudness growth over a wide range of frequencies.

## Installation

- A complete set of test materials (in a folder hierarchy) is available for
  download either as a compressed archive or a GitHub repository.
- This software is written in MATLAB and has been tested on a PC under
  Windows 11 running MATLAB R2021a.
- qCLS test materials are distributed under a Creative Commons licence
  (BY-NC-SA).

## Starting the test

1. In MATLAB, go to the qCLS folder, then open and run `addpathCLS.m` to add
   the subfolders to the MATLAB path.
2. Open **`qCLS_App.mlapp`** to load the qCLS app in App Designer.
3. Select the **Run** icon on the toolbar.

The main window of the graphical user interface will appear.

> **If you were told to open `qCLS_App_new.mlapp`, that file has been removed.**
> Despite its name it was the older of the two, last changed July 2024, and did
> not include the audiogram features described below. Both apps exposed the
> same set of functions, so nothing was lost by removing it. Editions of this
> manual before August 2026, including the PDF, name the `_new` file; use
> `qCLS_App.mlapp` instead.

![Figure 1. Main graphical user interface of the qCLS app. The response
categories shown here are the ones to use when instructing the participant.](manual_fig1_main_gui.jpg){ width=95% }

## Calibrate stimulus level (as needed)

Stimulus levels must be calibrated for your earphones or insert earphones. The
calibration tone is a 1000 Hz pure tone at **80 dB SPL**.

1. Couple your transducer to a calibration coupler connected to a sound level
   meter.
2. Press **Calibrate** on the GUI and adjust the output with your hardware or
   digital audio workstation until the level through the headphone measures
   80 dB SPL.
3. The tone plays for five seconds. Restart it as needed.

Every level presented, and every result, inherits this calibration.

## Subject ID

Enter the Subject ID before testing. It must begin with `NH` (normal hearing)
or `HL` (hearing loss), followed by three digits, for example `NH001`. The
prefix is used by the analysis scripts to separate the groups.

## Audiogram (optional)

The tracker can start a listener from a prior matched to their hearing rather
than from a population average. Left unused, the procedure behaves exactly as
before.

Place a file named `data/<SubjectID>_audiogram.txt` beside the test materials,
containing the thresholds at 250, 500, 750, 1000, 1500, 2000, 3000, 4000, 6000
and 8000 Hz, with a units line. The app reads it at the start of a run. Any
frequency that was not measured should be left as `NaN`; a missing frequency
falls back to the population distribution for that band rather than to a guess.

Equivalently, from a script:

```matlab
par = qCLS_setup(thr, 'hl');                          % conditioned prior
par = qCLS_setup(thr, 'hl', 'transducer', 'er3a');    % naming the transducer
par = qCLS_setup();                                   % unchanged, as qCLS_config
```

**Units and transducer both matter, and neither fails visibly.** The
regressions were fitted against thresholds in dB SPL, so dB HL must have the
RETSPL added, and which RETSPL depends on the transducer. On one audiogram the
lowest boundary at 250 Hz differs by about 10 dB between the default table and
ER-3A insert earphones. `units` therefore has no default, and an unrecognised
transducer name raises an error rather than falling back.

Available transducers: `legacy` (the default) and `er3a`.

> Only tables measured at BTNRH are offered: `legacy`, whose provenance is
> unrecorded, and `er3a`. Published figures for other transducers were removed
> after the ER-3A row from that source proved up to 15.5 dB low against the
> measured values. The Sennheiser HD 280 Pro also used here is a monitoring
> headphone with no standardised RETSPL and would have to be measured. If in
> doubt, leave the setting on `legacy` or omit the audiogram.

Conditioning on the audiogram is worth 0.396 dB, SE 0.116, t = 3.4, measured on
148 listeners replaying recorded responses.

## Give instructions to the participant

> In this experiment, you will be hearing sounds and judging how loud you think
> they are. You will do that by touching the coloured bars that you see on the
> screen. After you hear each sound, you will touch the bar that best matches
> how loud you thought the sound was. You can choose the bars that have labels,
> "Too Loud," "Very Loud," "Loud," "Medium," "Soft," "Very Soft" and "Can't
> Hear", and you can also choose the bars in between that do not have labels.
>
> First you will hear a sound. After it plays, the "Respond" box will turn
> green. At that time, touch (or click on) the bar that best describes how loud
> you thought the sound was. If you thought the sound was loud, you would touch
> the word "Loud." If you thought the sound was medium you would touch the word
> "Medium." Please also use the bars that don't have labels on them. If you
> thought the sound was in between loud and medium, you would touch the bar in
> between those two bars. If the "Respond" box lights up and you have not heard
> anything, touch "Can't Hear." You should choose "Too Loud" when you think a
> sound is loud enough that you would not want to listen to it for very long.
>
> The pitch of the sounds will be changing throughout the experiment. Remember,
> you are judging the loudness of the sound, not the pitch. Try to make each
> choice based on that sound alone. Try not to let the previous sound influence
> your choice. You may also hear the same sound more than once, so it is okay to
> make the same choice, such as choosing "Loud" twice in a row.
>
> As soon as you touch one of the bars, the "Respond" box will turn white and
> you will hear the next sound. The sounds will be played 100 times in each set,
> which takes about 5 minutes. There are no right or wrong answers. What matters
> is how you perceived the loudness of the sound.
>
> Do you have any questions?

> **Category names.** The labels above are the ones the app displays. Earlier
> revisions of this manual used "Extremely Loud" and "Not Heard", which are the
> terms from Brand and Hohmann (2002), the source the instructions were adapted
> from. Those were never the names shown on screen, so reading them aloud
> directs the participant to bars that do not exist.

## Running the test

Place the earphone in the listener's ear, then click **Run**. When ready, click
**OK** on the pop-up box to start. Stimuli begin and the GUI highlights the
response categories. The session completes after 100 stimuli.

Results are saved automatically as MATLAB data files in the `data` folder.

![Figure 2. The participant response window.](manual_fig2_response_window.jpg){ width=95% }

## Reading the result

The procedure carries a posterior over 21 anchor-frequency models rather than a
single fit, and reports a mixture over them:

```matlab
[mu, V, muMAP] = qcls.report();     % mixture mean, variance, and the mode
est = qCLS_estimate(struct('qcls', qcls));
```

Because it averages over the models rather than reading the most likely one,
the variance it returns includes the disagreement between them. The mixture
mean is 0.22 to 0.25 dB more accurate than the mode on 148 listeners.

`V` is worth attending to: a boundary with a large variance was not pinned down
by the run, and the mean alone should not be read as though it were.

## Analysis

In the `data_analysis` folder, run `data_analysis_main` in MATLAB.

## Acknowledgements

Software development for the qCLS test was supported by a grant from NIH
(DC008318). MATLAB code originally written by Daniel Rasetshwane at BTNRH and
modified slightly by Stephen Neely. The original MATLAB code was ported to App
Designer by Shen Yi. The adaptive-tracking algorithm was designed and coded by
Shen Yi at the University of Washington.

## References

Brand, T., and Hohmann, V. (2002). "An adaptive procedure for categorical
loudness scaling." *Journal of the Acoustical Society of America* 112,
1597–1604.
