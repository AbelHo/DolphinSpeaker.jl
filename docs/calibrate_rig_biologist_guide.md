# Calibration Assistant: one-page guide

The program measures how your camera and your hydrophones (or microphones) are lined up, so that a sound can be shown in the video picture. You type no commands, and your recordings are never changed.

## 1. What to record

Use the **same camera setting** as in your observations (each setting needs its own recordings). Set the camera and sound recorder clocks to the same time, and leave the camera's sound on.

**Checkerboard** (camera in its housing, under water). Put these videos in their own folder, without sound files.
- Hold the board **still for 3 s** in every corner, along every edge and in the middle, all squares visible, at a few tilts and distances.
- Then sweep it slowly across the whole picture. **Include the bottom third.**

**Clicker** (camera mounted on the array as in your observations). One folder per camera: its video and the recorder's sound files.
- Hold the clicker **still** and click 5 to 10 times at each of many places: top, bottom, corners and middle, at **1 to 4 m**, away from walls and the surface (echoes).
- Click a lot: **300 or more** per setting (often only 1 in 5 passes the sound check).
- With two rigs, record them **at the same time** if you can.
- **If the camera records no sound:** clap once (under water: knock two hard things together) in view of the camera and near the hydrophones, at the start and again at the end.
- **If a sync tone goes into the camera and one recorder channel:** in "Describe this rig" choose "A sync tone goes into the camera and one recorder channel" and give that channel. If each video has its own sound file (the recording stops and starts again), tick "Each video file has its own sound file".

## 2. Start the program

Double-click **Calibration Assistant** (Linux and Windows: desktop icon; macOS: the file "Calibration Assistant.command"). A page opens in your web browser. Calculations can take hours: you may close the page, but leave the computer on and awake.

## 3. The screens

| Screen | What you do | Picture |
|---|---|---|
| Home | Start a new calibration or open an earlier one. Its label says what it is waiting for. | [start](images/calibrate_rig/demo_01_home.png), [later](images/calibrate_rig/demo_14_home_finished.png) |
| Choose recordings | Tick the folders with your videos and sound. Folder names do not matter. Under "Where to save the results", open a folder with free space and press the button (default: CalibrationAssistant in your home folder). | [choose](images/calibrate_rig/demo_02_choose_recordings.png) |
| 1. Recordings | Check what was found. A camera the program does not know shows "Describe this rig". | [new camera](images/calibrate_rig/demo_03_unknown_camera.png), [known](images/calibrate_rig/demo_06_recordings_known.png) |
| Describe this rig | Pick a rig you already use, or type each sensor's position (cm) and recorder channel. Compare the drawings with the real array. | [empty](images/calibrate_rig/demo_04_rig_wizard_empty.png), [filled](images/calibrate_rig/demo_05_rig_wizard_filled.png) |
| 2. Check my data | Press the button, read each card, look at the pictures. Nothing is calibrated yet. | [before](images/calibrate_rig/demo_07_check_before.png), [result](images/calibrate_rig/demo_08_check_green.png) |
| 3. Calculate | Press Start or Continue. It stops by itself when it needs you. Before your review, choose **which pictures to check** (card "Which pictures do you want to check?": everything, or only the clicks the fit can use; per recording if you like; it shows the number of pictures and the time). | [your turn](images/calibrate_rig/demo_09_run_waiting_review.png), [done](images/calibrate_rig/demo_12_run_finished.png) |
| 4. Your review | Type your name, "Open review", mark the clicker, "Finish review". | [review](images/calibrate_rig/demo_10_review_tab.png), [saved](images/calibrate_rig/demo_11_reviews_done.png) |
| 5. Results | Read the report; print it or save it as PDF. Optional: **test on a dolphin recording** (see below). | [results](images/calibrate_rig/demo_13_results.png) |
| AI settings | Optional AI suggestions before your review. You always decide; "Off" is fine. | [AI](images/calibrate_rig/demo_15_ai_settings.png), [choose](images/calibrate_rig/demo_16_ai_choose_tool.png) |
| Setup check | What is missing on this computer, for the person who installs software. | [setup](images/calibrate_rig/demo_17_setup_check.png) |

The **Checklist** on the right starts with any question for you, then has one card per camera setting (for example "GoPro B, Stabilisation off"). Each card says **Ready**, **Provisional**, **Needs more recordings** or **Not installed**, and lists at most three things to do next. **Details in the report** opens the full explanation.

**Which pictures** (step 3, before the review): "Only the clicks the fit can use" shows just the pictures whose click passed the sound checks (clear sound, heard by both rigs); the calculation uses only these anyway. "Review everything" takes longer but also lets the sound checks themselves be tested later. A recording you have reviewed keeps its choice.

**In the review** (about 1.5 s a picture with AI suggestions, 3 s without; saved as you go): click the middle of the clicker's body (drag to show how sure you are) and press **Enter**. An orange circle is an AI suggestion: check it. Not in the picture: **x**. Hidden: **o**. Not sure: click your best guess, press **u**. Next, back, undo: **n**, **p**, **z**. Empty-looking pictures come last: after checking some, press **B** twice to mark the rest.

**Optional: test on a dolphin recording** (Results screen). Type the folder of one recording with dolphin clicks and press **Run the test** (a few minutes). You get about 30 video pictures, each with a red dot where the calibration places one click, and a yellow circle showing how uncertain it is. For each picture tick **On a dolphin**, **Not on a dolphin** or **Can't tell**, then press **Update the report**: the report shows the pictures and your count. A few wrong dots are normal (echoes). If most dots miss the animal, ask for help. If the test says the calibration was not made for that recording, choose a recording made with this set-up; only tick "Use the calibration even if…" when the camera and hydrophones have not moved.

## 4. The colours after "Check my data"

- **Green, "Enough data, continue":** go on.
- **Amber, "Probably enough; the result may be provisional":** you may go on; recording what the card asks makes it better.
- **Red, "Record more first":** record what the card says, then "Add folders" and check again. "Continue anyway" is possible, but the result may be wrong.

## 5. What "provisional" means

The calibration is installed and usable, but it did not pass every check; the Results screen says why. Use its positions with care, check that the dots in the report's test pictures sit on the clicker, and record what is asked to replace it. Nothing is ever overwritten. To pass, the checkerboard must cover all parts of the picture with this camera, clicks must cover at least 6 of the 9 parts, the typical error on clicks kept aside must be under 3 degrees and better than with no calibration, and the camera must not have turned more than 2 degrees since its last calibration. If the camera or hydrophones were moved or re-mounted, say so **before calculating**: "Rig settings", tick "Moved or re-mounted?" and give the date.

## 6. When to ask for help

Ask if the program does not start, "Setup check" shows "Missing", the same red **Problem** returns after you press Continue again, or the dots are clearly not on the clicker. Press **Copy details for support** (next to an error), send that text to the maintainer and say what you were doing.
