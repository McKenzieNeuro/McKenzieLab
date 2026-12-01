% 
% Change Log for Testing:

%   260529: 
%       Change filtering to lowpass 450 Hz then Downsample
%       Add timestamp downsampling
%       
%       Method:      
%           Add DBGwaveform to debug options, saves out waveformData and
%           amplifierData when read
%   260604
%       Use filtfilt for filtering, remove all Conv filters, add corrected timestamp
%       saving
%
%   260610
%       Add selection of model chanels 
%       Add save sessiondata for each subject
%
%   261116
%       Log EVERY feature vector + label + confidence + sample index to
%         features_core<boxID>_<nFeat>feat_<nClass>class_double.dat
%       Send running sample count with each model window (data{1,3})
%       modelOPs = model.ops (full copy), inputDur derived from model durFeat
%       Timestamps saved as uint32 (uint8 saturated at 255), no filtfilt on timestamps
%       sessiondata: added boxID, activeChanIdx, rtChannelID, ch_subj, ...
%       Model loaded for the correct box (modelPath{activeBoxIdx(boxID)})
%       DBGwaveform saves limited to first 20 and no longer overwrite one file
%
%
%
%


delete(gcp('nocreate'))
close(findall(groot,'type','figure'))
clear all %#ok<CLALL>


StartTime = [8,00]; % Time to begin recording in 24hr time, format = [hr,min]
nextDay = 0; % Start recording tomorrow?

startIter = 1; % Start on which day of the schedule
startBlock = 1; % Start on which block of the schedule

stimParam(1).name = 'Info';

stimParam(1).config(1).subject = ''; % Subject in box 1
stimParam(1).config(2).subject = ''; % Subject in box 2
stimParam(1).config(3).subject = 'PTP 8.0'; % Subject in box 3
stimParam(1).config(4).subject = 'PTP 8.2'; % Subject in box 4

activeBox = ~cellfun(@isempty,{stimParam(1).config.subject});

% CPU core roles
intanIO = 1;
thetaCalc = 2;
deltaCalc = 3;
predictModel = 4:4+sum(activeBox)-1;
dataSaver = predictModel(1,end)+1;
camReader = dataSaver+1;
camSaver = camReader+1;
frameLabeler = camSaver+1;
setup=frameLabeler+1;
DBGData=setup+1;
DBGplotData=DBGData+1;
DBGdiary=DBGplotData+1;
DBGwaveform=DBGdiary+1;

% Send tags
coreCom = 1;
startSig = 2;
timerSig = 3;
ampData = 4;
modelOut = 5;
videoData = 6;
diskFull = 7;

% To print debug statements for a given step or core, put its core number
% in to the debug_cores array like so:
% debug_cores=[intanIO,thetaCalc,deltaCalc,predictModel,dataSaver,camReader,camSaver,frameLabeler,setup,DBGplotData, DBGdiary];
% setup, to debug steps occurring outside of the parallel loop, should be 0

debug_cores=[intanIO,predictModel,dataSaver,frameLabeler,DBGplotData,DBGdiary,DBGwaveform];
debug=zeros(DBGdiary,1);
debug(debug_cores)=1;



% Program for experiment
% 1 = baseline
% 2 = open loop
% 3 = kindling
% 4 = closed loop
% 5 = induction peak
% 6 = induction decay
program = 1;

% Block types: 

% BL = Baseline
% stimNum_stimTrigger = Stim experiment.
%   stimNum = S1 or S2.
%   S1X or S2X = sham of respective stim
%   stimTrigger = O, tdC, ptC, dtC, bOp, ipC
%       O = Open loop
%       tdC = theta-delta trigger closed loop 
%       ptC = peak theta-delta trigger closed loop
%       dtC = decay theta-delta trigger closed loop
%       ipC = intelligent trigger

% Block schedule:
% [{Day1 block},{Day2 block},....];

for i = 1:4
    if program == 1 % Baseline

        schedule = [{'BL'},{'BL'},{'BL'},{'BL'},{'BL'},{'BL'},{'BL'}];
        duration = [3600*4];


    elseif program == 2 % Open loop

        schedule = [{'BL'  },{'BL'   },{'BL'  },{'BL'   },{'BL'  },{'BL'   };...
                    {'S1_O'},{'S1X_O'},{'S1_O'},{'S1X_O'},{'S1_O'},{'S1X_O'};...
                    {'BL'  },{'BL'   },{'BL'  },{'BL'   },{'BL'  },{'BL'   }];

        duration = [120;120;120];

    elseif program == 3 % Kindling

        schedule = [{'BL'  },{'BL'   },{'BL'  },{'BL'   },{'BL'  },{'BL'   };...
                    {'S2_O'},{'S2X_O'},{'S2_O'},{'S2X_O'},{'S2_O'},{'S2X_O'};...
                    {'BL'  },{'BL'   },{'BL'  },{'BL'   },{'BL'  },{'BL'   }];

        duration = [3600;3600*6;3600];

    elseif program == 4 % Closed loop

        schedule = [{'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'};...
                    {'S1X_ipC' },{'S1X_ipC'},{'S1X_ipC' },{'S1X_ipC'},{'S1X_ipC' },{'S1X_ipC'};...
                    {'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'},{'S1X_ipC'}];

        duration = [3600*1;3600*2;3600*1];
        % duration = [300;300;300];

    elseif program == 5 % Induction peak

        schedule = [{'BL'    },{'BL'},{'BL'    },{'BL'},{'BL'    },{'BL'};...
                    {'S1_O'  },{'SX'},{'S1_O'  },{'SX'},{'S1_O'  },{'SX'};...
                    {'S2_ptC'},{'SX'},{'S2_ptC'},{'SX'},{'S2_ptC'},{'SX'};...
                    {'BL'    },{'BL'},{'BL'    },{'BL'},{'BL'    },{'BL'}];

        duration = [3600;3600;10;3600];

    elseif program == 6 % Induction decay

        schedule = [{'BL'    },{'BL'},{'BL'    },{'BL'},{'BL'    },{'BL'};...
                    {'S1_O'  },{'SX'},{'S1_O'  },{'SX'},{'S1_O'  },{'SX'};...
                    {'S2_dtC'},{'SX'},{'S2_dtC'},{'SX'},{'S2_dtC'},{'SX'};...
                    {'BL'    },{'BL'},{'BL'    },{'BL'},{'BL'    },{'BL'}];

        duration = [3600;3600;10;3600];
    end

    stimParam(1).config(i).schedule = schedule;
    stimParam(1).config(i).duration = duration;
end

% Post Recording baseline
usePBL = 0;
durPBL = 3600*22;

% Video Settings:
fps = 10;
RecVid = 1; % Record from webcams, 1 = yes, 0 = no
showVideo = 1; % Show video feed from cameras, 1 = yes, 0 = no
labelFrames = 0; % Use CNN to label frames, 1 = yes, 0 = no

% Arduino Settings:
ArdPin{1,1} = 'D13'; % Arduino pin for LED.
ArdPin{2,1} = 'D8'; % Arduino pin for Timestamp.
LEDtime = 10; % Time between LED blinks is seconds

% Intan TCP:
useRHS = 0;
intanIP_RHS = '127.0.0.0'; % IP for RHS.
intanPort1_RHS = 5000; % Port for RHS commands.
intanPort2_RHS = 5001; % Port for RHS data output.
recIntan = 1; % Record data from Intan, 1 = yes, 0 = no
saveDS = 1; % Save downsampled data, 1 = yes, 0 = no
saveTS = 1; % Save downsampled timestamps, 1 = yes, 0 = no
saveStim = 0; % Save downsampled stim timeSpamps, 1 = yes, 0 = no
showData = 1; % Plot theta/dela data.
lengthData = 60; % seconds of data to store for plot.
saveTD = 1; % Save theta/delta to .dat.

saveAny=any([saveDS,saveTS,saveTD,saveStim]);

useRHD = 1;
intanIP_RHD = '127.0.0.1'; % IP for RHD.
intanPort1_RHD = 5000; % Port for RHD commands.
intanPort2_RHD = 5001; % Port for RHD data output.

boxRHS(1,1) = 1; % Box for RHS port A
boxRHS(2,1) = 2; % Box for RHS port B
boxRHS(3,1) = 3; % Box for RHS port C
boxRHS(4,1) = 4; % Box for RHS port D

boxRHD(1,1) = 5; % Box for RHD port A
boxRHD(2,1) = 6; % Box for RHD port B
boxRHD(3,1) = 7; % Box for RHD port C
boxRHD(4,1) = 8; % Box for RHD port D

% Stim parameters:

% Stim 1 (prophylactic):
stimParam(2).name = 'Stim 1';

% Ports for S1
stimParam(2).config(1).port = 'a';
stimParam(2).config(2).port = 'b';
stimParam(2).config(3).port = 'c';
stimParam(2).config(4).port = 'd';

% F Key for trigger
stimParam(2).config(1).fKey = 1;
stimParam(2).config(2).fKey = 2;
stimParam(2).config(3).fKey = 3;
stimParam(2).config(4).fKey = 4;

% Channel, [nan,nan] = unused, [c1,nan] = monopolar, [c1,c2] = bipolar.
stimParam(2).config(1).chan = [nan,nan];
stimParam(2).config(2).chan = [nan,nan];
stimParam(2).config(3).chan = [nan,nan];
stimParam(2).config(4).chan = [nan,nan];

% Amplitudes in uA.
stimParam(2).config(1).amp = 0;
stimParam(2).config(2).amp = 0;
stimParam(2).config(3).amp = 0;
stimParam(2).config(4).amp = 0;

% Stim polarity, -1 = Cathodic first, 1 = Anodic first. Ex: [-1,1].
stimParam(2).config(1).polarity = [-1,-1];
stimParam(2).config(2).polarity = [-1,-1];
stimParam(2).config(3).polarity = [-1,-1];
stimParam(2).config(4).polarity = [-1,-1];

% Phase duration in uS.
stimParam(2).config(1).duration = 200;
stimParam(2).config(2).duration = 200;
stimParam(2).config(3).duration = 200;
stimParam(2).config(4).duration = 200;

% use freq and duration
stimFreq = zeros(4,1);
stimFreq(1,1) = 0;
stimFreq(2,1) = 0;
stimFreq(3,1) = 0;
stimFreq(4,1) = 0;

stimDur = zeros(4,1);
stimDur(1,1) = 0;
stimDur(2,1) = 0;
stimDur(3,1) = 0;
stimDur(4,1) = 0;

pulsNum = zeros(4,1);
pulsNum(:,2) = 1;
period = zeros(4,1);
for i = 1:4

    pulsNum(i,1) = round(stimFreq(i,1)*stimDur(i,1));
    period(i,1) = 1000/stimFreq(i,1);
    if pulsNum(i,1) > 256

        pulsNum(i,1) = round(stimFreq(i,1));
        pulsNum(i,2) = stimDur(i,1);
        period(i,1) = 1000/stimFreq(i,1);
        while pulsNum(i,1)*period(i,1) > 950
            pulsNum(i,1) = pulsNum(i,1)-1;
        end
    end
end

% Number stim train of pulses
% stimParam(2).config(1).pulseNum = pulsNum(1,1);
stimParam(2).config(1).pulseNum = 4;
stimParam(2).config(2).pulseNum = 4;
stimParam(2).config(3).pulseNum = 4; 
stimParam(2).config(4).pulseNum = 4; 

% Train period in mS
% stimParam(2).config(1).period = period(1,1);
stimParam(2).config(1).period = 10;
stimParam(2).config(2).period = 10;
stimParam(2).config(3).period = 10;
stimParam(2).config(4).period = 10;

% Inter stim intervals in seconds, randomly selected.
ISI{1,1} = 30:35; % Open loop
ISI{2,1} = 10:15; % Theta/delt trig closed loop 
ISI{3,1} = 10:15; % Peak theta trig closed loop 
ISI{4,1} = 10:15; % Decay theta trig closed loop 
ISI{5,1} = 300; % Intelligent predictor closed loop

% Total number of stims applied in block. Inf = limited only by block time.
stimNum(1,1) = Inf; 

% Stim 2 (induction):
stimParam(3).name = 'Stim 2';

% Ports for S1
stimParam(3).config(1).port = 'a';
stimParam(3).config(2).port = 'b';
stimParam(3).config(3).port = 'c';
stimParam(3).config(4).port = 'd';

% F Key for trigger
stimParam(3).config(1).fKey = 5;
stimParam(3).config(2).fKey = 6;
stimParam(3).config(3).fKey = 7;
stimParam(3).config(4).fKey = 8;

% Channel, [nan,nan] = unused, [c1,nan] = monopolar, [c1,c2] = bipolar.
stimParam(3).config(1).chan = [nan,nan];
stimParam(3).config(2).chan = [nan,nan];
stimParam(3).config(3).chan = [nan,nan];
stimParam(3).config(4).chan = [nan,nan];

% Amplitudes in uA.
stimParam(3).config(1).amp = 0;
stimParam(3).config(2).amp = 0;
stimParam(3).config(3).amp = 0;
stimParam(3).config(4).amp = 0;

% Stim polarity, -1 = Cathodic first, 1 = Anodic first. Ex: [-1,1].
stimParam(3).config(1).polarity = [-1,-1];
stimParam(3).config(2).polarity = [-1,-1];
stimParam(3).config(3).polarity = [-1,-1];
stimParam(3).config(4).polarity = [-1,-1];

% Phase duration in uS.
stimParam(3).config(1).duration = 200;
stimParam(3).config(2).duration = 200;
stimParam(3).config(3).duration = 200;
stimParam(3).config(4).duration = 200;

% Number stim train of pulses
stimParam(3).config(1).pulseNum = 100;
stimParam(3).config(2).pulseNum = 100; 
stimParam(3).config(3).pulseNum = 100; 
stimParam(3).config(4).pulseNum = 100; 

% Train period in mS
stimParam(3).config(1).period = 100;
stimParam(3).config(2).period = 100;
stimParam(3).config(3).period = 100;
stimParam(3).config(4).period = 100;

% Inter stim intervals in seconds, randomly selected.
ISI{1,2} = 10; % Open loop
ISI{2,2} = 10; % Theta/delt trig closed loop 
ISI{3,2} = 10; % Peak theta trig closed loop 
ISI{4,2} = 10; % Decay theta trig closed loop 
ISI{5,2} = 10; % Intelligent predictor closed loop

% Total number of stims applied in block. Inf = limited only by block time.
stimNum(1,2) = Inf; 

% Input settings:

% Input channel for model, [] = unused.
dataChan{1,1} = []; % Port A
dataChan{2,1} = []; % Port B
dataChan{3,1} = []; % Port C
dataChan{4,1} = []; % Port D

% Input channel for T/D closed-loop, nan = unused.
tdChan(1,1) = nan; % Port A
tdChan(2,1) = nan; % Port B
% tdChan(3,1) = dataChan{3,1}(2); % Port C
tdChan(3,1) = nan; % Port C
tdChan(4,1) = nan; % Port D

% lengthTW_Filt = 5000; % Amount of data held for filter calculations in ms.
% lengthTW_Mean = 1000; % Amount of data held for averaging in ms. Must be <= lengthTW_Filt

threshold_tdC = 1; % Theda/delta threshold for closed loop.
threshold_ptC = 2; % Peak Theda/delta threshold for closed loop.
sustain_ptC = 4; % Peak Theda/delta sustain for closed loop in seconds.
threshold_dtC = 1; % Decay theda/delta threshold for closed loop.
sustain_dtC = 4; % Decay Theda/delta sustain for closed loop in seconds.

% Prediction:
usePrediction = 1;
modelPath{1,1} = 'R:\ASommer\Matlab\Models\model_pilo_bilateral_08JUN26.mat';
modelPath{2,1} = 'R:\ASommer\Matlab\Models\model_pilo_bilateral_08JUN26.mat';
modelPath{3,1} = 'R:\ASommer\Matlab\Models\model_pilo_bilateral_08JUN26.mat';
modelPath{4,1} = 'R:\ASommer\Matlab\Models\model_pilo_bilateral_08JUN26.mat';


% Analysis Settings
runAnalysis = 1;
sF = 20000; % Recording sample frequency
dSF = 1250; % Downsample frequency
use60HzFilt = 0;
ACfiltPath = 'R:\DGregg\MatLab\CNN60Hz.mat';
replaceFile = 1;

inputDur = 4*dSF; % default; overwritten below from model.ops.durFeat
if exist('modelPath','var') && exist('activeBox','var')
    durTmp = nan(1,4);
    for iB = find(activeBox)
        mTmp = load(modelPath{iB,1},'ops');
        durTmp(iB) = mTmp.ops.durFeat;
    end
    durTmp = durTmp(~isnan(durTmp));
    if numel(unique(durTmp)) ~= 1
        error('Active boxes use models with different durFeat; inputDur must be per-box.')
    end
    inputDur = round(durTmp(1)*dSF); % samples sent to the classifier
    clear durTmp mTmp iB
end

windowSec=5;
lengthTW_Filt = windowSec*dSF; % Amount of data held for filter calculations in ms.
lengthTW_Mean = 1*dSF; % Amount of data held for averaging in ms. Must be <= lengthTW_Filt

stimClass = 2; % Label to trigger stim
numConsec = 5*dSF; % Threshold of stimClass needed to trigger stim

activeChan(1,1:2,1) = [{'a-000'},{'CA1(R)-3mm'}];
activeChan(2,1:2,1) = [{'a-001'},{'CA1(R)-2mm'}];
activeChan(3,1:2,1) = [{'a-002'},{'CA1(R)-1mm'}];
activeChan(4,1:2,1) = [{'a-003'},{'M2(R)'}];
activeChan(5,1:2,1) = [{'a-004'},{'CA1(L)-3mm'}];
activeChan(6,1:2,1) = [{'a-005'},{'CA1(L)-2mm'}];
activeChan(7,1:2,1) = [{'a-006'},{'CA1(L)-1mm'}];
activeChan(8,1:2,1) = [{'a-007'},{'M2(L)'}];

activeChan(1,1:2,2) = [{'b-000'},{'CA1(R)-3mm'}];
activeChan(2,1:2,2) = [{'b-001'},{'CA1(R)-2mm'}];
activeChan(3,1:2,2) = [{'b-002'},{'CA1(R)-1mm'}];
activeChan(4,1:2,2) = [{'b-003'},{'M2(R)'}];
activeChan(5,1:2,2) = [{'b-004'},{'CA1(L)-3mm'}];
activeChan(6,1:2,2) = [{'b-005'},{'CA1(L)-2mm'}];
activeChan(7,1:2,2) = [{'b-006'},{'CA1(L)-1mm'}];
activeChan(8,1:2,2) = [{'b-007'},{'M2(L)'}];

activeChan(1,1:2,3) = [{'c-000'},{'CA1(R)-3mm'}];
activeChan(2,1:2,3) = [{'c-001'},{'CA1(R)-2mm'}];
activeChan(3,1:2,3) = [{'c-002'},{'CA1(R)-1mm'}];
activeChan(4,1:2,3) = [{'c-003'},{'M2(R)'}];
activeChan(5,1:2,3) = [{'c-004'},{'CA1(L)-3mm'}];
activeChan(6,1:2,3) = [{'c-005'},{'CA1(L)-2mm'}];
activeChan(7,1:2,3) = [{'c-006'},{'CA1(L)-1mm'}];
activeChan(8,1:2,3) = [{'c-007'},{'M2(L)'}];

activeChan(1,1:2,4) = [{'d-000'},{'M2(R)1'}];
activeChan(2,1:2,4) = [{'d-001'},{'M2(R)2'}];
activeChan(3,1:2,4) = [{'d-002'},{'CA1(R)-1mm'}];
activeChan(4,1:2,4) = [{'d-003'},{'CA1(R)-2mm'}];
activeChan(5,1:2,4) = [{'d-004'},{'M2(L)1'}];
activeChan(6,1:2,4) = [{'d-005'},{'M2(L)2'}];
activeChan(7,1:2,4) = [{'d-006'},{'CA1(L)-1mm'}];
activeChan(8,1:2,4) = [{'d-007'},{'CA1(L)-2mm'}];


%%
checkMatprefs()
WL = webcamlist;

useCam = true(1,length(WL));
 
for i = 1:length(WL)
     if strcmp(WL{i,1},'HD Pro Webcam C920') == 0
         useCam(1,i) = false;
     end
end

for i = 1:length(useCam)
    if useCam(1,i) == 1

        cam = webcam(i);
        sp = rgb2gray(snapshot(cam));
        sp(:,:,2:5) = 0;
        for ii = 2:5
            sp(:,:,ii) = rgb2gray(snapshot(cam));
        end
        if mean(sp,'all') <= 50
            WL(i,2) = {'N/A'};
            continue
        end
        preview(cam)
        while 1
    
            prompt = 'Label WebCam, hit Cancel to skip';
            dlgtitle = 'Input';
            camLabel = inputdlg(prompt,dlgtitle,[1,40],WL(i,1));
            if ~isempty(camLabel)
                camLabel = str2double(camLabel);
                if ~isnan(camLabel)
                    WL{i,2} = camLabel;
                    break
                else
                    waitfor(warndlg('Enter the number of the sticker on the top-left of the cage','Warning'));
                end
            else
                WL{i,2} = 'N/A';
                break
            end
        end
        closePreview(cam)
    else
        WL{i,2} = 'N/A';
    end
end

if size(WL,1) > 0

    for i = 1:length(useCam)
        if strcmp(WL{i,2},'N/A') == 0
            WL{i,3} = char(stimParam(1).config(WL{i,2}).subject+" ("+WL{i,2}+")");
        else
            WL{i,3} = 'N/A';
        end
    end
    
    [camChoice,~] = listdlg('PromptString','Select cameras.','ListString',WL(:,3),'SelectionMode','multiple');
    numCam = length(camChoice);
    WLc = WL(camChoice,:);
    [~,iWL] = sortrows(WLc(:,2));
    iWL = iWL';
    
    % Res = cam.AvailableResolutions;
    % [resChoice,~] = listdlg('PromptString','Select resolution.','ListString',Res,'SelectionMode','single');
    % Dim = symsepchar(Res{1,resChoice},'x');
    % Dim = [str2double(Dim{1,2}),str2double(Dim{1,1})];
    Dim = [480,640];
    clear cam
end

port = {'a','b','c','d'};
for i = 1:size(activeChan,3)
    activeChan(:,3,i) = {0};
    if ~isempty(stimParam(1).config(i).subject)
        [chanChoice,~] = listdlg('PromptString',{'Select active channels for';['port ',port{1,i},'.']},...
            'ListString',activeChan(:,1,i),'SelectionMode','multiple','Initialvalue',[dataChan{i,1}]);
        activeChan(chanChoice,3,i) = {1};
    end
end
numChan = sum(cell2mat(activeChan(:,3,:)),'all');

if labelFrames == 1
    % CNNPathName = uigetdir(cd,'Select folder for CNN');
    CNNPathName = 'R:\Analysis\SeizureForecasting\NNforecasting\';
end

for i = 1:size(activeChan,3)
    dataChan(:,3,i) = {0};
    if ~isempty(stimParam(1).config(i).subject)
        [chanChoice,~] = listdlg('PromptString',{'Select active channels for';['port ',port{1,i},'.']}, ...
            'ListString',activeChan(:,1,i),'SelectionMode','multiple','Initialvalue',[dataChan{i,1}]);
        dataChan{i,1} = chanChoice;
    end
end

PathName = uigetdir(cd,'Select folder for Datastore');
cd(PathName);

promptMessage = sprintf('Would you like to copy to another directory?');
titleBarCaption = 'settings';
copyAction = questdlg(promptMessage, titleBarCaption, 'Yes','No','Yes');

codeUsed = mfilename("fullpath");

if strcmp(copyAction,'Yes') == 1
    copyPathName = uigetdir(cd,'Select directory');
    save([copyPathName,'\config.mat'])
end


save([PathName,'\config.mat'])

%%

% save sessiondata structure
ID = 0;
IDrt = 0;      % running row count in the real-time saved amplifier file
nBoxSeen = 0;  % running index among active boxes (= predictModel core index)
for ii = 1:length(stimParam(1).config)
    if ~isempty(stimParam(1).config(ii).subject)
        sessiondata.subject = stimParam(1).config(ii).subject;
        sessiondata.channelID = ID+1:ID+length(activeChan(:,:,ii)); % this method of stating the channels should take into account empty boxes
        ID = ID+length(activeChan(:,:,ii));
        sessiondata.channel = activeChan(:,2,ii);
        sessiondata.model = modelPath{ii,1};
        sessiondata.scriptName = mfilename;
        sessiondata.program = program;
        sessiondata.schedule = schedule;
        sessiondata.blockDurations = duration;
        sessiondata.modelChans = dataChan{ii,1};
        % --- 261116: mapping needed for real-time vs offline feature comparison
        % channelID (above) = rows of this subject in Intan's amplifier.dat/.lfp
        %   (8 per box, assumes all 8 channels of the port are enabled in Intan)
        % rtChannelID       = rows of this subject in amplifier_*Ch_1.25KHz_int16.dat
        %   (only ACTIVE channels are streamed/saved)
        actMask = logical(cell2mat(activeChan(:,3,ii)));
        mTmp = load(modelPath{ii,1},'ops');
        if max(mTmp.ops.ch_subj) > sum(actMask)
            error('Box %d: model ch_subj (%s) exceeds number of active channels (%d).', ...
                ii, num2str(mTmp.ops.ch_subj), sum(actMask));
        end
        nBoxSeen = nBoxSeen+1;
        sessiondata.boxID = nBoxSeen;
        sessiondata.boxNum = ii;
        sessiondata.activeChanIdx = find(actMask)';          % port channel numbers streamed; ch_subj indexes this list
        sessiondata.activeChanNames = activeChan(actMask,2,ii);
        sessiondata.rtChannelID = IDrt+1:IDrt+sum(actMask);
        IDrt = IDrt+sum(actMask);
        sessiondata.ch_subj = mTmp.ops.ch_subj;
        sessiondata.modelChanNames = sessiondata.activeChanNames(mTmp.ops.ch_subj);
        sessiondata.modelDurFeat = mTmp.ops.durFeat;
        sessiondata.fsRT = dSF;
        clear mTmp actMask
        savename = sprintf('%s\\%s.sessiondata.mat',PathName,sessiondata.subject);
        save(savename,'sessiondata');
    end
end




%%

clc

% some quick checks
if lengthTW_Mean > lengthTW_Filt
    error('lengthTW_Mean must be <= lengthTW_Filt.')
end

if any(extractfield(stimParam(2).config,'chan') == extractfield(stimParam(3).config,'chan'),'all')
    sameS1S2 = 1;
else
    sameS1S2 = 0;
end



% Stim F keys
fKeyStim = [1:4;5:8]';

% Color bank for target labels
CB = [255,0,0]; % Red
CB(2,:) = [0,255,0]; %Green
CB(3,:) = [0,0,255]; % Blue
CB(4,:) = [255,255,0]; % Yellow
CB(5,:) = [255,0,255]; % Magenta
CB(6,:) = [0,255,255]; % Cyan
CB(7,:) = [255,102,0]; % Orange
CB(8,:) = [138,43,226]; % Violet
CB(9,:) = [64,224,208]; % Turquoise
CB(10,:) = [93,60,33]; % Chocolate

textOut = parallel.pool.DataQueue;
afterEach(textOut,@disp);

stopBox = parallel.pool.DataQueue;
afterEach(stopBox,@makeBox);

if showVideo == 1
    global videoOut %#ok<GVMIS,TLEV>
    videoOut = parallel.pool.DataQueue;
    afterEach(videoOut,@plotFrame);
end

if showData == 1
    dataOut = parallel.pool.DataQueue;
    afterEach(dataOut,@plotData);
end

if usePrediction == 1
    labelOut = parallel.pool.DataQueue;
    afterEach(labelOut,@plotLabel);
end

if labelFrames == 1
    load([CNNPathName,'\netCNN.mat'])
    inputSize = netCNN.Layers(1,1).InputSize(1,1:2);
    numTarget = netCNN.Layers(end-2,1).NumFilters;
end

if isempty(gcp('nocreate'))
    parpool('local',frameLabeler);
end

begin = 0;

spmd(frameLabeler)
    if (spmdIndex == intanIO) && (begin == 0)
        disp('Init Intan Vars')
        intanSend = 0;
        intanRead_RHS = 0;
        intanRead_RHD = 0;
        Ard = [];
        begin=begin+1;
    end
end

vStartTime = (StartTime(1,1)*3600)+(StartTime(1,2)*60);
for Iter = startIter:size(stimParam(1).config(1).schedule,2)
    begin=1;



    disp(['Iter: ',num2str(Iter)])
    disp(['Will start at ',num2str(StartTime(1,1)),':',num2str(StartTime(1,2))]); 
    while 1
        if nextDay == 0
            if getTime >= vStartTime-90
                nextDay = 1;
                break
            end
        elseif nextDay == 1
            if getTime <= vStartTime
                nextDay = 0;
            end
        end
        pause(0.01);
    end

    for I = 1:1+usePBL


        disp(['I: ',num2str(I)])
        Now = clock; %#ok<CLOCK>
        Time = [num2str(Now(1,2)),'-',num2str(Now(1,3)),'-',num2str(Now(1,1)),'(',num2str(Now(1,4)),'.',num2str(Now(1,5)),')'];
        
        currentBlock = cell(1,1,4);
        currentTimes = nan(1,4);
        for i = 1:4
            if activeBox(1,i) == 1
                if I == 1
                    numBlock = length(stimParam(1).config(i).schedule(:,Iter));
                    currentBlock(1:numBlock,1,i) = stimParam(1).config(i).schedule(:,Iter);
                    for ii = 1:length(stimParam(1).config(i).duration)
                        currentTimes(ii,i) = stimParam(1).config(i).duration(ii,1);
                    end
                else
                    currentBlock{1,1,i} = 'BL';
                    currentTimes(1,:) = durPBL;
                end
            else

                for ii = 1:length(stimParam(1).config(i).duration)
                    currentBlock(ii,1,i) = {'N/A'};
                    currentTimes(ii,i) = nan;
                end
            end
        end
        currentTimes = mean(currentTimes,2,'omitnan');
        
        % % Replaced above section with section from closedLoopV9.m
        % currentBlock = cell(1,1,4);
        % currentTimes = nan(1,4);
        % for i = 1:4
        %     if ~isempty(stimParam(1).config(i).subject)
        %         if I == 1
        %             numBlock = length(stimParam(1).config(i).schedule(:,Iter));
        %             currentBlock(1:numBlock,1,i) = stimParam(1).config(i).schedule(:,Iter);
        %             for ii = 1:length(stimParam(1).config(i).duration)
        %                 currentTimes(ii,1) = stimParam(1).config(i).duration(ii,1);
        %             end
        %         else
        %             currentBlock{1,1,i} = 'BL';
        %             currentTimes(1,:) = durPBL;
        %         end
        %     else
        %         currentBlock(:,1,i) = {'N/A'};
        %     end
        % end
        % currentTimes = mean(currentTimes,2,'omitnan');

        if I == 1
            SB = startBlock;
            seshPathName = [PathName,'\',Time];
        else
            SB = 1;
            seshPathName = [PathName,'\',Time,'_BL'];
        end            
            
        if debug(predictModel)==1
            debugFolder=[seshPathName,'\Debugging\'];
            if exist(debugFolder)==0
                mkdir(debugFolder);
            end
            datacheck=0;
            featcheck=0;
        end

        if debug(DBGdiary)==1
            diary('off');
            Now = clock; %#ok<CLOCK>
            Time = [num2str(Now(1,2)),'-',num2str(Now(1,3)),'-',num2str(Now(1,1)),'(',num2str(Now(1,4)),'.',num2str(Now(1,5)),')'];
            diaryPath = [debugFolder,'diary_',Time,'.txt'];
            diary(diaryPath);
        end

        seshStim = zeros(size(currentBlock,3),3,size(currentBlock,1));
        for i = 1:size(currentBlock,1)
    
            % Check stimNum
            seshStim(squeeze(contains(currentBlock(i,1,:),'S1')),1,i) = 1;
            seshStim(squeeze(contains(currentBlock(i,1,:),'S2')),1,i) = 2;
            
            % Check stimTrig
            seshStim(squeeze(contains(currentBlock(i,1,:),'O')),2,i) = 1;
            seshStim(squeeze(contains(currentBlock(i,1,:),'tdC')),2,i) = 2;
            seshStim(squeeze(contains(currentBlock(i,1,:),'ptC')),2,i) = 3;
            seshStim(squeeze(contains(currentBlock(i,1,:),'dtC')),2,i) = 4;
            seshStim(squeeze(contains(currentBlock(i,1,:),'ipC')),2,i) = 5;

            % Check if sham
            seshStim(squeeze(contains(currentBlock(i,1,:),'X')),3,i) = 1;
        end
    
        if useRHS == 1 && sameS1S2 == 1
            [~,~,reStart] = ind2sub(size(seshStim(:,1,:)),find(seshStim(:,1,:) == 2,1,'first'));
            if isempty(reStart)
                reStart = 0;
            end
        else
            reStart = 0;
        end
        
        eval(['mkdir ',seshPathName]);
        send(textOut,['Directory set to: ',seshPathName])
    
        if isempty(gcp('nocreate')) == 1
            parpool('local',frameLabeler);
            disp('Connecting to hardware...');
        end
        
        spmd(frameLabeler)

            mpiSettings('DeadlockDetection','off');    
            
            if spmdIndex == intanIO
                if debug(intanIO)==1
   
                    try
                        disp('spmdIndex: ',num2str(spmdIndex))
                    catch
                        disp('cannot disp spmdIndex')
                    end
                    try
                        disp('intanRead_RHS: ',num2str(intanRead_RHS))
                    catch
                        disp('cannot disp intanRead_RHS')
                    end
                    try
                        disp('intanRead_RHD: ',num2str(intanRead_RHD))
                    catch
                        disp('cannot disp intanRead_RHD')
                    end
                    try
                        disp('intanSend: ',num2str(intanSend))
                    catch
                        disp('cannot disp intanSend')
                    end
                end


                

                comIssue = cell(8,2);
                comIssue{1,1} = 'RHS Commands';
                comIssue{2,1} = 'RHS Data';
                comIssue{3,1} = 'RHD Commands';
                comIssue{4,1} = 'Arduino';
                comIssue{5,1} = 'dataSaver';
                comIssue{6,1} = 'camReader';
                comIssue{7,1} = 'camSaver';
                comIssue{8,1} = 'frameLabeler';
                comIssue(:,4) = {0};
                
                if debug(intanIO)==1
                    send(textOut,'Checking hardware');
                    send(textOut,'Checking Intan RHS commands')
                end



                % Connect and test connection to RHS commands
                if useRHS == 1
                    t = 0;
                    if ~isa(intanSend,'tcpclient') || ~isvalid(intanSend)
                        while 1
                            try
                                disp('RHS 1')
                                intanSend = tcpclient(intanIP_RHS,intanPort1_RHS);
                                write(intanSend,uint8('execute RescanPorts;'));
                                send(textOut,'Connected to Intan RHS commands')
                                break
                            catch
                                try
                                    write(intanSend,uint8('execute RescanPorts;'));
                                    send(textOut,'Connected to Intan RHS commands')
                                    break
                                catch
                                    send(textOut,'Issue connecting to Intan RHS commands')
                                    pause(1)
                                    t = t+1;
                                    if t == 60
                                        send(textOut,'Connection to Intan timed out')
                                        comIssue{1,2} = 1;
                                        break
                                    end
                                end
                            end
                        end
                    else
                        flush(intanRead_RHS)
                        send(textOut,'Reusing existing RHS command connection')
                    end
                else
                    send(textOut,'RHS disabled')
                end

                send(textOut,'Checking Intan RHS data output')

                % Connect to RHS data output and test connection
                if useRHS == 1
    
                    t = 0;
                    if ~isa(intanRead_RHS,'tcpclient') || ~isvalid(intanRead_RHS)
                       while 1     
                            try
                                intanRead_RHS = tcpclient(intanIP_RHS,intanPort2_RHS);
                                flush(intanRead_RHS)
                                send(textOut,'Connected to Intan RHS data output')
                                break
                            catch
                                try
                                    flush(intanRead_RHS)
                                    send(textOut,'Connected to Intan RHS data output')
                                    break
                                catch
                                    send(textOut,'Issue connecting to Intan data output')
                                    pause(1)
                                    t = t+1;
                                    if t == 60
                                        send(textOut,'Connection to Intan data output timed out')
                                        comIssue{2,2} = 1;
                                        break
                                    end
                                end
                            end
                       end
                    else
                        flush(intanRead_RHS)
                        send(textOut,'Reusing existing RHS data connection')
                    end
                else
                    send(textOut,'RHS disabled')

                end
                
                send(textOut,'Checking Intan RHD commands')

                % Connect and test connection to RHD commands
                if useRHD == 1
                    t = 0;
                    if ~isa(intanSend,'tcpclient') || ~isvalid(intanSend)
                        while 1     
                            try 
                                send(textOut,'Connecting to Intan RHD commands')
                                intanSend = tcpclient(intanIP_RHD,intanPort1_RHD);
                                disp(['valid  ', num2str(isvalid(intanSend))])
                                write(intanSend,uint8('execute RescanPorts;'));
                                send(textOut,'Connected to Intan RHD commands')
                                break
                            catch
                                try                               
                                    send(textOut,'Retrying Connection to Intan RHD commands')
                                    write(intanSend,uint8('execute RescanPorts;'));
                                    send(textOut,'Connected to Intan RHD commands')
                                    break
                                catch
                                    send(textOut,'Issue connecting to Intan RHD commands')
                                    disp(intanSend)
                                    pause(1)
                                    t = t+1;
                                    if t == 60
                                        send(textOut,'Connection to Intan timed out')
                                        comIssue{3,2} = 1;
                                        break
                                    end
                                end
                            end
                        end
                    else
                        send(textOut,'Reusing existing RHD command connection')
                    end
                else
                    send(textOut,'RHD disabled')
                end
                send(textOut,'Checking Intan RHD data output')

                if useRHD == 1
                    t = 0;
                    if ~isa(intanRead_RHS,'tcpclient') || ~isvalid(intanRead_RHS)
                        while 1
                            try
                                send(textOut,'Connecting to Intan RHD data output')
                                intanRead_RHS = tcpclient(intanIP_RHD,intanPort2_RHD);
                                flush(intanRead_RHS)
                                send(textOut,'Connected to Intan RHD data output')
                                break
                            catch
                                try
                                    send(textOut,'Retrying Connection to Intan RHD data output')
                                    flush(intanRead_RHS)
                                    send(textOut,'Connected to Intan RHD data output')
                                    break
                                catch
                                    send(textOut,'Issue connecting to Intan data output')
                                    pause(1)
                                    t = t+1;
                                    if t == 60
                                        send(textOut,'Connection to Intan data output timed out')
                                        comIssue{2,2} = 1;
                                        break
                                    end
                                end
                            end
                        end
                    else
                        send(textOut,'Reusing existing RHD data connection')
                    end
                else
                    send(textOut,'RHD disabled')
                end

                if ~isa(intanSend,'tcpclient') || ~isvalid(intanSend)
                    disp('Valid loop works')
                end

                % Connect to Arduino and test connection
                t = 0;
                if isempty(Ard) || ~isvalid(Ard)
                    while 1
                        try
                            Ard = arduino('com3','Uno');
                            send(textOut,'Connected to Arduino')
                            break
                        catch
                            try
                                writeDigitalPin(Ard,ArdPin{1,1},1);
                                writeDigitalPin(Ard,ArdPin{1,1},0);
                                send(textOut,'Connected to Arduino')
                                break
                            catch
    
                                send(textOut,'Issue connecting to Arduino')
                                pause(1)
                                t = t+1;
                                if t == 60
                                    send(textOut,'Connection to Arduino timed out')
                                    comIssue{4,2} = 1;
                                    break
                                end
                            end
                        end
                    end
                else
                    send(textOut,'Reusing existing Arduino connection')
                end
                % Make sure all cores started correctly
                comIssue{5,2} = spmdReceive(dataSaver,coreCom);
                comIssue{6,2} = spmdReceive(camReader,coreCom);
                comIssue{7,2} = spmdReceive(camSaver,coreCom);
                comIssue{8,2} = spmdReceive(frameLabeler,coreCom);
                allClear = sum(cell2mat(comIssue(:,2)));
                if allClear == 0
                    send(textOut,'Hardware check passed');
                end
                spmdSend(allClear,[dataSaver,camReader,camSaver,frameLabeler],coreCom);
    
                if allClear == 0
    
                    % Set up RHS channel parameters
                    if intanSend ~= 0 && useRHS==1
    
                        write(intanSend,uint8(['set Filename.Path ',seshPathName,';']));
                        write(intanSend,uint8('set FileFormat OneFilePerSignalType;'));
                        write(intanSend,uint8('set Filename.BaseFilename RHS;'));
    
                        % Enable TCP recording for active channels
                        for i = 1:size(activeChan,3)
                            for ii = 1:size(activeChan,1)
                                 if activeChan{ii,3,i} == 1
                                    write(intanSend,uint8(['set ',activeChan{ii,1,i},'.tcpdataoutputenabled true;']));
                                end
                            end
                        end
                        
                        % Set up stim parameters
                        if I == 1                                            
                            for i = 2:size(stimParam,2)
                                if i == 2
                                    setStim(intanSend,1,stimParam(2).config)
                                else
                                    if sameS1S2 == 0
                                        setStim(intanSend,1,stimParam(3).config)
                                    end
                                end
                            end
                        end
                        write(intanSend,uint8('execute uploadstimparameters;'));
                        tic
                    end
                    
                    % Set file info for RHD
                    if intanSend ~= 0 && useRHD==1
                        write(intanSend,uint8(['set Filename.Path ',seshPathName,';']));
                        write(intanSend,uint8('set FileFormat OneFilePerSignalType;'));
                        write(intanSend,uint8('set Filename.BaseFilename RHD;'));

                        % Enable TCP recording for active channels
                        for i = 1:size(activeChan,3)
                            for ii = 1:size(activeChan,1)
                                 if activeChan{ii,3,i} == 1
                                    write(intanSend,uint8(['set ',activeChan{ii,1,i},'.tcpdataoutputenabled true;']));
                                end
                            end
                        end
                    end
                    
                    % Make pollable queue for stopBox
                    qW = parallel.pool.PollableDataQueue;
    
                    % Create cell to hold all block titles
                    blockText = cell(size(currentBlock,1),size(currentBlock,3));
                    for i = 1:size(currentBlock,1)
                        for ii = 1:size(currentBlock,3)
                            if strcmp(currentBlock{i,ii},'N/A') == 0
                                if strcmp(currentBlock{i,1,ii},'BL') == 1
                                    blockText{i,ii} = ['Box ',num2str(boxRHS(ii,1)),' Baseline'];
                                elseif contains(currentBlock{i,1,ii},'O') == 1
                                    blockText{i,ii} = ['Box ',num2str(boxRHS(ii,1)),' Open Loop'];
                                elseif contains(currentBlock{i,1,ii},'tdC') == 1
                                    blockText{i,ii} = ['Box ',num2str(boxRHS(ii,1)),' Theta/delta trigger closed loop'];
                                elseif contains(currentBlock{i,1,ii},'ptC') == 1
                                    blockText{i,ii} = ['Box ',num2str(boxRHS(ii,1)),' Peak theta/delta trigger closed loop'];
                                elseif contains(currentBlock{i,1,ii},'dtC') == 1
                                    blockText{i,ii} = ['Box ',num2str(boxRHS(ii,1)),' Decay theta/delta trigger closed loop'];
                                elseif contains(currentBlock{i,1,ii},'ipC') == 1
                                    blockText{i,ii} = ['Box ',num2str(boxRHS(ii,1)),' Intelligent prediction closed loop'];
                                elseif strcmp(currentBlock{i,1,ii},'SX') == 1
                                    blockText{i,ii} = ['Box ',num2str(boxRHS(ii,1)),' Sham Stim'];
                                end
                            end
                        end
                    end
            
                    % Calculations for accurate parsing
                    if useRHS==1
                        formatBytesPerBlock=128;
                    else
                        formatBytesPerBlock=128;
                    end
                    waveformBytesPerFrame = 4+2*numChan;
                    waveformBytesPerBlock = formatBytesPerBlock*waveformBytesPerFrame+4;
                    blocksToRead_hs1 = 79;
                    blocksToRead_hs2 = 79;
                    blocksToRead_hs2(2,1) = 79;
                    blocksToRead_hs2(3,1) = 79;
                    blocksToRead_hs2(4,1) = 79;
                    bytesToRead_hs1 = waveformBytesPerBlock*blocksToRead_hs1;
                    bytesToRead_hs2 = waveformBytesPerBlock*blocksToRead_hs2;
                    blockCycle = 1;
    
                    sampleCount = 0; % running count of 1.25 kHz samples written to amplifier_*.dat (per channel)
                    wfCount = 0;     % DBGwaveform save counter
                    disp('Pre Allocating Vars')
                    % Pre-allocate counters and data stores
                    reRun = 0;
                    countP = 1;
                    timeWindow = zeros(size(activeChan,1),lengthTW_Filt,size(activeChan,3));
                    % timeWindow = zeros(size(activeChan,1),lengthTW_Filt);
                    tdSend = zeros(size(tdChan,1),lengthTW_Filt);
                    dataSec = zeros(5,1,length(tdChan));
                    allData = zeros(5,lengthData,length(tdChan));
                    labels = zeros(size(activeChan,3),1);
                    allLabels = zeros(size(activeChan,3),lengthData);
                    stimDat = uint8(zeros(8,dSF));
                    saveCell = cell(1,5);
                    
                    disp('Warming Cores')
                    % Warm up calc cores
                    spmdSend(timeWindow(:,:,1),[thetaCalc,deltaCalc],ampData);
                    theta = spmdReceive(thetaCalc,ampData);
                    delta = spmdReceive(deltaCalc,ampData);
    
                    disp('Showing Data')
                    if showData == 1
                        send(dataOut,{allData,activeBox,WLc,iWL})
                    end
    
                    if usePrediction == 1
                        send(labelOut,{allLabels,activeBox,WLc,iWL})
                    end
                    
                    % Set index of TCP data
                    count = 1;
                    idxRead = zeros(128,2);
                    for i3 = 1:size(activeChan,3)
                        for i4 = 1:size(activeChan,1)
                            if activeChan{i4,3,i3} == 1
                                idxRead(count,1) = i3;
                                idxRead(count,2) = str2double(activeChan{i4,1,i3}(3:end))+1;
                                count = count+1;
                            end
                        end
                    end
    
                    % Wait for stim upload to complete
                    pause(15-toc)
                    
                    % sync with system clock
                    send(textOut,'Syncing hardware');
                    while getTime < vStartTime
                        pause(0.001);
                    end
    
                    % Open stop box
                    send(stopBox,qW);
                    
                    stopExp = 0;
                    diskWarn = 0;

                    % Start camReader core
                    spmdSend(0,camReader,startSig)
                    disp('near start recording')
                    % Start recording
                    if intanSend ~= 0 && useRHS == 1
                        if recIntan == 0
                            write(intanSend,uint8('set runMode run;'));
                        else
                            write(intanSend,uint8('set runMode record;'));
                        end
                    end
                    if intanSend ~= 0 && useRHD == 1
                        disp('AA')
                        write(intanSend,uint8('set runMode record;'));
                        disp('AB')
                    end
                    disp('near stop exp')
                    stopExp = 0;
                    for i = SB:size(currentBlock,1)

                        stimCounter = zeros(size(currentBlock,3),2);
                        for ii = 1:currentTimes(i,1)
    
                            % Pause if the recording needs to be stopped to change the parameters
                           
                            if i == reStart && ii == 1
                                reRun = 1;
                                newParams = stimParam(3).config;                                    
                            end
                          
                            
                            if reRun == 1
                                
                                reRun = 0;
                                countP = countP+1;
                                send(textOut,'----------')
                                send(textOut,'Pausing recording to update parameters...')
                                disp('2')
                                write(intanSend,uint8('set runMode stop;'));
                                pause(0.1)
                                write(intanSend,uint8('execute RescanPorts;'));
                                write(intanSend,uint8(['set Filename.BaseFilename RHS_P',num2str(countP),';']));
                                setStim(intanSend,1,newParams)
                                write(intanSend,uint8('execute uploadstimparameters;'));
                                flush(intanRead_RHS)
                                pause(15)
                                write(intanSend,uint8('set runMode record;'));
                            end
    
                            % Wait for data
                            while intanRead_RHS.NumBytesAvailable < waveformBytesPerBlock
                                pause(0.0001)
                            end
                            disp('near sync signal')

                            % Send sync signal to camReader
                            spmdSend(1,camReader,timerSig);
    
                            if rem(ii,LEDtime) == 1
    
                                t2 = tic;
                                % Turn on block marker
                                if ii == 1
                                    writeDigitalPin(Ard,ArdPin{2,1},1);
                                end

                                % Turn on LED
                                writeDigitalPin(Ard,ArdPin{1,1},1);
                                if ii == 1
                                
                                    % Prealocate Stim trigger counters
                                    nextISI = zeros(size(currentBlock,3),1);
                                    for i3 = 1:length(nextISI)
                                        if seshStim(i3,1,i) > 0
                                            nextISI(i3,1) = datasample(ISI{seshStim(i3,2,i),seshStim(i3,1,i)},1);
                                        end
                                    end
                                    countISI = zeros(size(currentBlock,3),2);
                                    stimCount = zeros(size(currentBlock,3),2);
                                    stimTrig = zeros(size(currentBlock,3),2);
                                    ptC_Count = zeros(size(currentBlock,3),2);
                                    dtC_Count = zeros(size(currentBlock,3),2);
                                    pastPeak = zeros(size(currentBlock,3),2);
                                    labelCount = zeros(size(currentBlock,3),2);
                                    
                                    % Display current block for each box
                                    send(textOut,'----------')
                                    for i3 = 1:size(currentBlock,3)
                                        send(textOut,blockText{i,i3})
                                    end
                                end
    
                                % Pause for 0.2s
                                while toc(t2) < 0.2
                                    pause(0.0001)
                                end
                                % Turn off LED
                                writeDigitalPin(Ard,ArdPin{1,1},0);

                                % Turn off block marker
                                if ii == 1
                                    writeDigitalPin(Ard,ArdPin{2,1},0);
                                end
                            end
    
                            % Check if stop box has been closed
                            send(stopBox,1);
                            boxClose = poll(qW);
                            if ~isempty(boxClose)
                                stopExp = 1;
                                break
                            end

                            % If the disk is full stop
                            if spmdProbe(camSaver,diskFull)
                                spmdReceive(camSaver,diskFull);
                                diskWarn = 1;
                                break
                            end

                            % Wait till 0.5s on Intan has passed and read                          
                            while intanRead_RHS.NumBytesAvailable < bytesToRead_hs1
                                pause(0.0001)
                            end
                            disp('Reading Array...')
                            % Read data and decode
                            waveformArray = read(intanRead_RHS,bytesToRead_hs1);

                            if debug(DBGwaveform) && wfCount < 20
                              s = struct("savedata",waveformArray);
                              debugWAData=['waveformarray_shift',num2str(wfCount),'.mat'];
                              save([debugFolder,debugWAData],"-fromstruct",s);
                            end

                            [amplifierData,timeStamps,offset] = byte2doublefiltfilt(waveformArray,numChan,formatBytesPerBlock,blocksToRead_hs1,sF,dSF);
                            disp('Read Array')

                            if debug(DBGwaveform) && wfCount < 20
                              s = struct("savedata",amplifierData);
                              debugWAData=['amplifierData_shift',num2str(wfCount),'.mat'];
                              save([debugFolder,debugWAData],"-fromstruct",s);
                              wfCount = wfCount+1;
                            end

                            % If read cycle gets offset find the offset and correct
                            if offset > 0
                                send(textOut,['Read offset of ',num2str(offset),' detected.'])
                                waveformArray(1:offset) = [];
                                waveformArray = [waveformArray,read(intanRead_RHS,offset)];  %#ok<AGROW>
                                [amplifierData,timeStamps,offset] = byte2doublefiltfilt(waveformArray,numChan,formatBytesPerBlock,blocksToRead_hs1,sF,dSF);
                                send(textOut,'Corrected')
                            end
                            numSample = size(amplifierData,2);
                            
                            sampleCount = sampleCount + numSample;
                            disp('Sort Amp Data by Subject...')
                            % Sort amp data by subject into an array [channel,data,subject]
                            readWindow = zeros(size(activeChan,1),numSample,size(activeChan,3));
                            for i3 = 1:numChan
                                readWindow(idxRead(i3,2),:,idxRead(i3,1)) = amplifierData(i3,:);
                            end
                            disp('Sorted Amp Data by Subject')

                            % Update time window
                            disp('Circshift Time Window...')

                            timeWindow = circshift(timeWindow,-numSample,2);
                            disp('Updating Time Window...')

                            timeWindow(:,end-numSample+1:end,:) = readWindow;
                            disp('Updated Time Window')

                            % Pull channels for T/D
                            for i3 = 1:size(tdChan,1)
                                if ~isnan(tdChan(i3,1))
                                    tdSend(i3,:) = timeWindow(tdChan(i3,1),:,i3);
                                end
                            end
    
                            %Send timeWindow to calc cores for parallel computation
                            spmdSend(tdSend,[thetaCalc,deltaCalc],ampData);

                            
                            if usePrediction == 1
                                iCore = 1;
                                for i3 = 1:length(activeBox)
    
                                    if activeBox(1,i3) == 1
                                        spmdSend({i3,timeWindow(idxRead(idxRead(:,1)==i3,2),end-inputDur+1:end,i3),sampleCount},predictModel(1,iCore),ampData);
                                        iCore = iCore+1;
                                    end
                                end
                            end

                            if ~isa(intanSend,'tcpclient') || ~isvalid(intanSend)
                                disp('intanSend TCP connection not present')
                            else
                                disp('still valid')

                            end

                            % Receive T/D data from calc cores
                            try
                                theta = spmdReceive(thetaCalc,ampData);
                            catch
                                theta = 0;
                            end
                            try
                                delta = spmdReceive(deltaCalc,ampData);
                            catch
                                delta = nan;
                            end                            

                            % Get T/D ratio
                            ToD = theta./delta;
                            
                            % Receive labels from predict cores
                            if usePrediction == 1
                                for i3 = predictModel
                                    try
                                        modelData = spmdReceive('any',modelOut);
                                        labels(modelData(1,1),1) = modelData(1,2);
                                    catch
                                        labels(modelData(1,1),1) = 0;
                                    end
                                end
                                allLabels = circshift(allLabels,-1,2);
                                allLabels(:,1) = labels;
                                send(labelOut,{allLabels,activeBox,WLc,iWL})
                            end
                            disp('Predictions Recieved')

                            % Send to datasaver core if enabled
                            saveCell = cell(1,5);
                            if saveDS == 1
                                saveCell{1,1} = amplifierData;
                                disp('saveamp')
                            end
                            if saveTS == 1
                                saveCell{1,2} = timeStamps;
                                disp('savets')
                            end
                            if saveTD == 1
                                saveCell{1,3} = ToD;
                                disp('savetod')
                            end
                            if usePrediction == 1
                                saveCell{1,4} = labels;
                                disp('savelabel')
                            end

                            disp('100')
                            spmdSend(saveCell,dataSaver,ampData);
                            disp('Data sent to DataSaver core')

                            % Decide which channels to stim and when
                            stim = zeros(size(currentBlock,3),2);
                            for i3 = 1:size(seshStim,1)

                                dataSec(1,1,i3) = ToD(i3,1);
                                if seshStim(i3,2,i) == 0 % BL
                                    dataSec(2:5,1,i3) = 0;
                                    continue
                                else
                                    if countISI(i3,seshStim(i3,1,i)) == 0
                                        if stimCount(i3,seshStim(i3,1,i)) < stimNum(1,seshStim(i3,1,i))
                                            if seshStim(i3,2,i) == 1 % O
                                                stim(i3,seshStim(i3,1,i)) = 1;
                                                stimTrig(i3,seshStim(i3,1,i)) = 1;
                                                nextISI(i3,1) = datasample(ISI{1,seshStim(i3,1,i)},1)+stimDur(i3,1);
                                            elseif seshStim(i3,2,i) == 2 % tdC

                                                stim(i3,seshStim(i3,1,i)) = (ToD(i3,1) > 0 && ToD(i3,1) < threshold_tdC);
                                                if stim(i3,seshStim(i3,1,i)) == 1
                                                    stimTrig(i3,seshStim(i3,1,i)) = 1;
                                                    nextISI(i3,1) = datasample(ISI{2,seshStim(i3,1,i)},1)+stimDur(i3,1);
                                                end
                                            elseif seshStim(i3,2,i) == 3 % ptC
                                                if ToD(i3,1) >= threshold_ptC

                                                    ptC_Count(i3,seshStim(i3,1,i)) = ptC_Count(i3,seshStim(i3,1,i))+1;
                                                    if ptC_Count(i3,seshStim(i3,1,i)) >= sustain_ptC
                                                        stim(i3,seshStim(i3,1,i)) = 1;
                                                        stimTrig(i3,seshStim(i3,1,i)) = 1;
                                                        nextISI(i3,1) = datasample(ISI{3,seshStim(i3,1,i)},1)+stimDur(i3,1);
                                                        ptC_Count(i3,seshStim(i3,1,i)) = 0;
                                                    end
                                                else
                                                    ptC_Count(i3,seshStim(i3,1,i)) = 0;
                                                end
                                            elseif seshStim(i3,2,i) == 4 % dtC
                                                if ToD(i3,1) >= threshold_ptC && pastPeak(i3,seshStim(i3,1,i)) == 0
                                                    pastPeak(i3,seshStim(i3,1,i)) = 1;                    
                                                elseif ToD(i3,1) > 0 && ToD(i3,1) < threshold_dtC && pastPeak(i3,seshStim(i3,1,i)) == 1

                                                    dtC_Count(i3,seshStim(i3,1,i)) = dtC_Count(i3,seshStim(i3,1,i))+1;
                                                    if dtC_Count(i3,seshStim(i3,1,i)) >= sustain_dtC                            
                                                        stim(i3,seshStim(i3,1,i)) = 1;
                                                        stimTrig(i3,seshStim(i3,1,i)) = 1;
                                                        nextISI(i3,1) = datasample(ISI{4,seshStim(i3,1,i)},1)+stimDur(i3,1);
                                                        pastPeak(i3,seshStim(i3,1,i)) = 0;
                                                        dtC_Count(i3,seshStim(i3,1,i)) = 0;
                                                    end
                                                else
                                                    dtC_Count(i3,seshStim(i3,1,i)) = 0;
                                                end
                                            elseif seshStim(i3,2,i) == 5 % ipC
                                                if labels(i3,1) == stimClass

                                                    labelCount(i3,1) = labelCount(i3,1)+1;
                                                    if labelCount(i3,1) >= numConsec
                                                        stim(i3,seshStim(i3,1,i)) = 1;
                                                        stimTrig(i3,seshStim(i3,1,i)) = 1;
                                                        nextISI(i3,1) = datasample(ISI{5,seshStim(i3,1,i)},1)+stimDur(i3,1);
                                                        labelCount(i3,1) = 0;
                                                    end
                                                else
                                                    if labelCount(i3,1) > 0
                                                        labelCount(i3,1) = labelCount(i3,1)-1;
                                                    end
                                                end
                                            end

                                            if stim(i3,seshStim(i3,1,i)) == 1
                                                stimCounter(i3,seshStim(i3,1,i)) = pulsNum(i3,2);
                                            end
                                        end
                                    end
                                    if stimTrig(i3,seshStim(i3,1,i)) == 1
                                        countISI(i3,seshStim(i3,1,i)) = countISI(i3,seshStim(i3,1,i))+1;
                                    end
                                    if countISI(i3,seshStim(i3,1,i)) >= nextISI(i3,1)
                                        countISI(i3,seshStim(i3,1,i)) = 0;
                                        stimTrig(i3,seshStim(i3,1,i)) = 0;
                                    end
                                end                            
                                dataSec(2,1,i3) = (nextISI(i3,1)-countISI(i3,seshStim(i3,1,i)))/nextISI(i3,1);
                                if isnan(dataSec(2,1,i3)) || dataSec(2,1,i3) == 1
                                    dataSec(2,1,i3) = 0;
                                end
                                dataSec(3,1,i3) = ptC_Count(i3,seshStim(i3,1,i))/sustain_ptC;
                                dataSec(4,1,i3) = pastPeak(i3,seshStim(i3,1,i));
                                dataSec(5,1,i3) = dtC_Count(i3,seshStim(i3,1,i))/sustain_dtC;
                            end

                            stimCount = stimCount+stim;
                            disp('Update data plots')
                            % Update data plots
                            if showData == 1
                                allData = circshift(allData,-1,2);
                                allData(:,end,:) = dataSec;
                                if debug(DBGplotData); disp(allData); end
                                send(dataOut,{allData,activeBox,WLc,iWL})
                                if debug(DBGplotData); disp('send to dataOut'); end

                            end
    
                            % % Make command array
                            % stimOut = '';
                            % if sum(stimCount)>0
                            %     idxStim = 0;
                            %     for i3 = 1:size(stim,2)
                            %         for i4 = 1:size(stim,1)
                            %             idxStim = idxStim+1;
                            %             if seshStim(i4,3,i) == 0
                            %                 if stimCounter(i4,i3) > 0
                            %                     stimOut = [stimOut,['execute ManualStimTriggerPulse F',num2str(stimParam(i3+1).config(i4).fKey),';']]; %#ok<AGROW>
                            %                     stimCounter(i4,i3) = stimCounter(i4,i3)-1;
                            %                 end
                            %                 stimDat(idxStim,round(dSF*0.85)) = 1;
                            %             end
                            %         end
                            %     end
                            % end
                            
                           % Wait till 0.75s on Intan has passed
                            while intanRead_RHS.NumBytesAvailable < waveformBytesPerBlock*blocksToRead_hs1/2
                                pause(0.0001)
                            end
    
                            % Execute f key presses to Intan
                            % if ~isempty(stimOut)
                            %     write(intanSend,uint8(stimOut));
                            % end
    
                            % Wait till 1.0s on Intan has passed
                            while intanRead_RHS.NumBytesAvailable < bytesToRead_hs2(blockCycle,1)
                                pause(0.0001)
                            end

                            % Send sync signal to camReader
                            spmdSend(0,camReader,timerSig);

                            % Read data and decode
                            waveformArray = read(intanRead_RHS,bytesToRead_hs2(blockCycle,1));
                            [amplifierData,timeStamps,~] = byte2doublefiltfilt(waveformArray,numChan,formatBytesPerBlock,blocksToRead_hs2(blockCycle,1),sF,dSF);
                            if debug(intanIO) && debug(DBGData); disp(amplifierData); end

                            numSample = size(amplifierData,2);
                            
                            sampleCount = sampleCount + numSample;
                            disp('Sending to dataSaver Core')
                            % Send to datasaver core if enabled
                            saveCell = cell(1,5);
                            if saveDS == 1
                                saveCell{1,1} = amplifierData;
                            end
                            if saveTS == 1
                                saveCell{1,2} = timeStamps;
                            end
                            if saveStim == 1
                                saveCell{1,5} = stimDat;
                                stimDat(:) = 0;
                            end

                            disp('200')
                            spmdSend(saveCell,dataSaver,ampData);
                            disp('201')
                            % Sort amp data by subject into an array [channel,data,subject]
                            readWindow = zeros(size(activeChan,1),numSample,size(activeChan,3));
                            disp('202')

                            for i3 = 1:numChan
                                readWindow(idxRead(i3,2),:,idxRead(i3,1)) = amplifierData(i3,:);
                            end
                            if debug(intanIO); disp('Line 1501'); disp(readWindow); end

                            % Update time window

                            timeWindow = circshift(timeWindow,-numSample,2);
                            if debug(intanIO) && debug(DBGData); disp('Line 1506'); disp('time window'); disp(timeWindow); end

                            timeWindow(:,end-numSample+1:end, :) = readWindow;
                            if debug(intanIO) && debug(DBGData); disp('Line 1509'); disp('time window'); disp(timeWindow); end

                            disp(['blockCycle: ',num2str(blockCycle)])
                            disp('206')

                            blockCycle = blockCycle+1;
                            if blockCycle >= 5
                                blockCycle = 1;
                            end
                        end

                        if stopExp == 1 || diskWarn == 1
                            break
                        end
                    end                    
                    
                    if intanSend ~= 0
                        write(intanSend,uint8('set runMode stop;'));
                    end

                    if stopExp == 0 || diskWarn == 1
                        send(stopBox,[]);
                    end

                    spmdSend([],camReader,timerSig)
                    flush(intanRead_RHS)

                    send(textOut,'----------')
                    send(textOut,'Recording finished.')
    
                    % Send stop to datasaver core if enabled
                    if saveAny == 1
                        spmdSend([],dataSaver,ampData);
                    end
                
                    diary('off');

                    % Disable stim and TCP channels after recording finishes
                    if intanSend ~= 0
    
                        if useRHS==1
                            for i = 2:3
                                setStim(intanSend,0,stimParam(i).config)
                            end
                        end
    
                        % Disable TCP recording for active channels
                        for i = 1:size(activeChan,3)
                            for ii = 1:size(activeChan,1)
                                 if activeChan{ii,3,i} == 1
                                    write(intanSend,uint8(['set ',activeChan{ii,1,i},'.tcpdataoutputenabled false;']));
                                end
                            end
                        end
    
                        write(intanSend,uint8('execute uploadstimparameters;'));
                        pause(15)
                    end
                end

                spmdSend([],[thetaCalc,deltaCalc,predictModel],ampData);
            elseif spmdIndex == thetaCalc                
                while 1
                    try
                        if spmdProbe(intanIO,ampData) == 1
                            
                            try
                                timeWindow = spmdReceive(intanIO,ampData);
                            catch
                                disp('thetaCalc: failed to get data')
                                % Do nothing
                            end
    
                            if isempty(timeWindow)
                                break
                            end
    
                            % Calculate mean theta amp
                            theta = abs(hilbert(bandpass(timeWindow',[5,12],dSF)));
                            thetaMean = mean(theta(end-lengthTW_Mean:end,:))';
        
                            spmdSend(thetaMean,intanIO,ampData)
                            disp('thetaCalc sent')

                        else
                            pause(0.001)
                        end
                    catch
                        spmdSend(0,intanIO,ampData)
                        send(textOut,'Unknown packet')
                    end
                end
            elseif spmdIndex == deltaCalc
                while 1
                    try
                        if spmdProbe(intanIO,ampData) == 1
                            
                            try
                                timeWindow = spmdReceive(intanIO,ampData);
                            catch
                                disp('deltaCalc: failed to get data')
                                % Do nothing
                            end
    
                            if isempty(timeWindow)
                                break
                            end
    
                            % Calculate mean delta amp
                            delta = abs(hilbert(bandpass(timeWindow',[1,4],dSF)));
                            deltaMean = mean(delta(1:lengthTW_Mean,:))';
        
                            spmdSend(deltaMean,intanIO,ampData)
                            disp('deltaCalc sent')

                        else
                            pause(0.001)
                        end
                    catch
                        spmdSend(0,intanIO,ampData)
                        send(textOut,'Unknown packet')
                    end
                end
            elseif any(spmdIndex == predictModel)

                boxID = find(predictModel == spmdIndex);
                fID_feat = -1; % feature log handle (-1 = not open); exist() is not allowed inside spmd
                
                if usePrediction == 1
                    activeBoxIdx = find(activeBox);
                    model = load(modelPath{activeBoxIdx(boxID),1}); % box number, not core index
                    nChannel = length(model.ops.ch_subj);
                    freq = model.ops.freqs;
                    nFreq = length(freq);
                    feat = nan(1,nFreq*nChannel+(2*nChannel));

                    modelOPs = model.ops;   % full copy so offline and real-time use identical ops
                    modelOPs.Fs = dSF;
                    if isfield(model.ops,'Fs') && model.ops.Fs ~= dSF
                        send(textOut,sprintf('WARNING: model.ops.Fs = %g but real-time Fs = %g',model.ops.Fs,dSF))
                    end
                    if round(modelOPs.durFeat*dSF) ~= inputDur
                        error('model durFeat (%g s) does not match inputDur (%d samples)',modelOPs.durFeat,inputDur)
                    end
                    % ---- feature log: one row per prediction
                    % row = [sampleEnd, label, conf(1:nClass), feat(1:nFeat)] as double
                    nFeat = numel(feat);
                    try, nClass = numel(model.rusTree.ClassNames); catch, nClass = 2; end %#ok<NOCOMMA>
                    fID_feat = fopen(sprintf('%s\\features_core%d_%dfeat_%dclass_double.dat',seshPathName,boxID,nFeat,nClass),'w');
                    featSizeWarned = false;
                end
    
                while 1                    
                    if spmdProbe(intanIO,ampData) == 1
                        disp('Entering predictModel')

                        data = spmdReceive(intanIO,ampData);                        
                        if ~isempty(data)
                            if debug(predictModel); disp('getting boxNum'); end

                            boxNum = data{1,1};
                            inputdata = data{1,2};
                            sampleEnd = data{1,3}; % index (1.25 kHz, 1-based) of last sample in this window within amplifier_*.dat
                            inputdata = inputdata(modelOPs.ch_subj,:);
                            % inputdata = inputdata/0.195;

                            if debug(predictModel)
                                if datacheck < 20
                                    s = struct("savedata",inputdata);
                                    debugFileData=['datacheck_shift',num2str(datacheck),'_core',num2str(boxID),'.mat'];
                                    save([debugFolder,debugFileData],"-fromstruct",s);
                                    datacheck = datacheck+1;
                                end
                            end

                            if debug(predictModel); disp(size(inputdata)); end
                        
                            % Get Feature Extraction function from model alias 
                            %if ~any(any(abs(data) > model.ops.art_thres))
                            if ~any(any(abs(inputdata) > inf))
                                
                                
                                if debug(predictModel); disp('generating feats'); end
                                feat = modelOPs.features(inputdata',[],modelOPs);

                                if debug(predictModel)
                                    if featcheck < 20
                                        s = struct("savedata",feat);
                                        debugFileFeats=['datacheck_feats',num2str(featcheck),'_core',num2str(boxID),'.mat'];
                                        save([debugFolder,debugFileFeats],"-fromstruct",s);
                                        featcheck = featcheck+1;
                                    end
                                end

                                if debug(predictModel); disp('generated feats'); end
                                %run through model
                                [label,conf] = predict(model.rusTree,feat);
                                if numel(feat) == nFeat
                                    cRow = nan(1,nClass); nC = min(nClass,numel(conf)); cRow(1:nC) = conf(1:nC);
                                    fwrite(fID_feat,[sampleEnd double(label) cRow feat(:)'],'double');
                                elseif ~featSizeWarned
                                    send(textOut,sprintf('WARNING: feature length %d ~= %d, not logged',numel(feat),nFeat))
                                    featSizeWarned = true;
                                end
                                
                                if debug(predictModel); disp('prediction made'); end
                                
                                disp(conf)
                                spmdSend([boxNum,label],intanIO,modelOut)
                                if debug(predictModel); disp('prediction sent'); end
                            else
                                if debug(predictModel); disp('error, sending empty amp data'); end
                                spmdSend([],intanIO,ampData)
                                if debug(predictModel); disp('error, sent empty amp data'); end
                                spmdSend([boxNum,0],intanIO,modelOut)
                                if debug(predictModel); disp('error, sent no labels'); end

                            end
                        else
                            break
                        end
                    else
                        pause(0.001)
                       
                    end
                end
                if fID_feat > 0, fclose(fID_feat); end
            elseif spmdIndex == dataSaver
    
                % Send check to hardwareTimer
                comIssue = 0;
                if debug(dataSaver)==1; disp('dataSaver: opening files'); end
                try
                    if saveDS == 1
                        fID_amp = fopen([seshPathName,'\amplifier_',num2str(numChan),'Ch_',num2str(dSF/1000),'KHz_int16.dat'],'w');
                     
                    end
                    if saveTS == 1
                        fID_ts = fopen([seshPathName,'\timestamps_',num2str(dSF/1000),'KHz_uint32.dat'],'w');
                     
                    end
                    if saveTD == 1
                        fID_ToD = fopen([seshPathName,'\ToD_2Ch_',num2str(dSF/1000),'_uint8.dat'],'w');
                        
                    end
                    if usePrediction == 1
                        fID_labels = fopen([seshPathName,'\Labels_2Ch_',num2str(dSF/1000),'_uint8.dat'],'w');
                        
                    end
                    if saveStim == 1
                        fID_stim = fopen([seshPathName,'\Stim_8Ch_',num2str(dSF/1000),'KHz_uint8.dat'],'w');
                    end
                catch
                    comIssue = 1;
                    if debug(dataSaver)==1; disp('dataSaver: comIssue in file opening'); end

                end
                if debug(dataSaver)==1; disp('dataSaver: sending to intanIO'); end
                spmdSend(comIssue,intanIO,coreCom)
                if debug(dataSaver)==1; disp('dataSaver: sent to intanIO'); end
                comIssue = spmdReceive(intanIO,coreCom);
                if comIssue == 0
                    if debug(dataSaver)==1; disp('dataSaver: no comIssue'); end

                    while 1
                        if spmdProbe(intanIO,ampData) == 1
                            
                            try
                                saveCell = spmdReceive(intanIO,ampData);
                            catch
                                if debug(dataSaver)==1; disp('dataSaver: error recieving saveCell'); end
                            end

                            if ~isempty(saveCell)
                                if saveDS == 1
                                   fwrite(fID_amp,saveCell{1,1},'int16');
                                   if debug(dataSaver)==1; disp('dataSaver: saveDS complete'); end

                                end
                                if saveTS == 1
                                   fwrite(fID_ts,saveCell{1,2},'uint32');
                                   if debug(dataSaver)==1; disp('dataSaver: saveTS complete'); end

                                end
                                if saveTD == 1
                                   fwrite(fID_ToD,saveCell{1,3}*25,'uint8');
                                   if debug(dataSaver)==1; disp('dataSaver: saveTD complete'); end

                                end
                                if usePrediction == 1
                                    fwrite(fID_labels,saveCell{1,4},'uint8');
                                    if debug(dataSaver)==1; disp('dataSaver: savePrediction complete'); end

                                end
                                if saveStim == 1
                                    fwrite(fID_stim,saveCell{1,5},'uint8');
                                    if debug(dataSaver)==1; disp('dataSaver: savestim complete'); end

                                end
                            else
                                if debug(dataSaver)==1; disp('dataSaver: error in saveCell loop'); disp(saveCell); disp('saveCell'); end

                                break
                            end
                        else
                            pause(0.001)
                        end
                    end

                    if saveDS == 1
                       fclose(fID_amp);
                    end
                    if saveTS == 1
                        fclose(fID_ts);
                    end
                    if saveTD == 1
                        fclose(fID_ToD);
                    end
                    if usePrediction == 1
                        fclose(fID_labels);
                    end
                    if saveStim == 1
                        fclose(fID_stim);
                    end
                end
            elseif spmdIndex == camReader
                
                comIssue = 0;
                cam = cell(numCam,1); 
                for ii = 1:numCam
                    try
                        % Create all webcam objects
                        cam{ii,1} = webcam(camChoice(1,ii));
                    catch
                        comIssue = 1;
                        send(textOut,['Could not connect to webcam ', num2str(ii)])
                    end
                end
                spmdSend(comIssue,intanIO,coreCom)
                comIssue = spmdReceive(intanIO,coreCom);                
                if debug(camReader)==1; disp('camReader connected'); end

                if comIssue == 0
                    
                    ck = zeros(1,numCam);
                    frame = uint8(zeros(Dim(1,1),Dim(1,2),3,numCam)); 
                    errorCode = uint8([0,255,0;255,0,255;0,255,0]);
    
                    if showVideo == 1                        
                        send(videoOut,{frame+255,WLc,iWL}); %#ok<SPGV>   
                        if debug(camReader)==1; disp('video sent'); end

                    end
                    
                    try
                        spmdReceive(intanIO,startSig);
                    catch
                    end
    
                    while 1
                        if spmdProbe(intanIO,timerSig) == 1
    
                            % wait for timer signal
                            try
                                go = spmdReceive(intanIO,timerSig);
                            catch
                                go = 1;
                            end
                            % if debug(camReader)==1; disp('camreader: timer recieved'); end

                            if ~isempty(go)
                                while spmdProbe(intanIO,timerSig) == 0
                                    for i3 = 1:numCam
                                        try
                                            frame(:,:,:,i3) = snapshot(cam{i3,1});
                                            ck(1,i3) = 0;
                                        catch
                                            try
                                                send(textOut,['Could not get frame from cam ',num2str(i3)])
                                                send(textOut,'Atempting to reconnect...')
                                                cam{i3,1} = webcam(camChoice(1,i3));
                                                frame(:,:,:,i3) = snapshot(cam{i3,1});
                                            catch
                                                if ck(1,i3) < 6
                                                    send(textOut,['Failed to connect to cam ',num2str(i3)])
                                                    ck(1,i3) = ck(1,i3)+1;
                                                else 
                                                    send(textOut,['Connection to cam ',num2str(i3),' lost.'])
                                                end
                                                frame(:,:,:,i3) = uint8(zeros(Dim(1,1),Dim(1,2),3)); 
                                                frame(1:3,1:3,1,i3) = errorCode;
                                            end
                                        end
                                    end
                                    spmdSend(frame,camSaver,videoData);
                                    % if debug(camReader)==1; disp('camreader: videoData sent'); end

                                end
                                spmdSend(0,camSaver,videoData);
                                % if debug(camReader)==1; disp('camreader: videoData sent'); end

                                go = spmdReceive(intanIO,timerSig);
                                if isempty(go)
                                    break
                                end
                            else
                                break
                            end
                        else
                            pause(0.0001)
                        end
                    end
                    spmdSend([],camSaver,videoData);
                end
            elseif spmdIndex == camSaver    
                if debug(camSaver)==1; disp('camSaver: init'); end

                comIssue = 0;
                if RecVid == 1
                    try
                        % Create all video writer objects
                        VidFileName = cell(numCam,1);
                        writerObj = cell(numCam,1);
                        errorCode = uint8([0,255,0;255,0,255;0,255,0]);
            
                        for ii = 1:numCam
                            VidFileName{ii,1} = [WL{camChoice(1,ii),3}(1,1:end-4),'.mp4'];
                            writerObj{ii,1} = VideoWriter([seshPathName,'\',VidFileName{ii,1}],'MPEG-4'); %#ok<TNMLP>
                            writerObj{ii,1}.FrameRate = fps;
                            open(writerObj{ii,1});
                        end
                        if debug(camSaver)==1; disp('camSaver: video file opened'); end

                        if labelFrames == 1
                            
                            writerObj_Pose = cell(numCam,1);
                            for ii = 1:numCam    
                                VidFileName{ii,1} = [WL{camChoice(1,ii),3}(1,1:end-4),'_Pose.mp4'];
                                writerObj_Pose{ii,1} = VideoWriter([seshPathName,'\',VidFileName{ii,1}],'MPEG-4'); %#ok<TNMLP>
                                writerObj_Pose{ii,1}.FrameRate = fps;
                                open(writerObj_Pose{ii,1});
                            end
                            if debug(camSaver)==1; disp('camSaver: pose video file opened'); end

                        end
                    catch
                        send(textOut,'Could not create video files')
                        comIssue = 1;
                    end
                end
                spmdSend(comIssue,intanIO,coreCom)
                comIssue = spmdReceive(intanIO,coreCom);

                if comIssue == 0
                    if debug(camSaver)==1; disp('camSaver: no comIssue'); end

                    frames = uint8(zeros(Dim(1,1),Dim(1,2),3,numCam,40));
    
                    while 1

                        numFrames = 0;                            
                        while 1
                            if spmdProbe(camReader,videoData) == 1
                                
                                try
                                    frame = spmdReceive(camReader,videoData);
                                catch
                                    continue
                                end

                                if size(frame,1) > 1
    
                                    if showVideo == 1
                                        if videoOut.QueueLength < 10 %#ok<SPGV>
                                            send(videoOut,{frame,WLc,iWL}); %#ok<SPGV>
                                        end
                                    end
    
                                    numFrames = numFrames+1;
                                    frames(:,:,:,:,numFrames) = frame;
                                else
                                    break
                                end
                            else
                                pause(0.001)
                            end
                        end
    
                        if isempty(frame)
                            break
                        end
                        
                        if numFrames > 0
                            syncFrames = frames(:,:,:,:,round(linspace(1,numFrames,fps)));
                        end
    
                        if labelFrames == 1
                            spmdSend(syncFrames,frameLabeler,videoData);
                        end                    
                        
                        if debug(camSaver)==1; disp('entering RecVid loop'); end

                       if RecVid == 1
                            for i3 = 1:fps
                                for i4 = 1:numCam    
                                    if all(syncFrames(1:3,1:3,1,i4,i3) ~= errorCode,'all')
                                        try
                                            writeVideo(writerObj{i4,1},syncFrames(:,:,:,i4,i3));
                                        catch
                                            spmdSend(1,intanIO,diskFull);
                                        end
                                    end
                                    if labelFrames == 1
                                        frames = spmdReceive(frameLabeler,videoData);
                                        writeVideo(writerObj_Pose{i4,1},frames(:,:,:,i4,i3));
                                    end                       
                                end
                            end
                            if debug(camSaver)==1; disp('camSaver: video segment written'); end

                        end
                    end

                    spmdSend([],frameLabeler,videoData);
    
                    send(textOut,'Finalizing video files.')
                    for ii = 1:numCam
                        close(writerObj{ii,1});
                    end  
                end
            elseif spmdIndex == frameLabeler                
                if debug(frameLabeler)==1; disp('frameLabeler: init'); end

                comIssue = 0;
                blobAnalyserCNN = vision.BlobAnalysis('BoundingBoxOutputPort',false,'AreaOutputPort',true,'CentroidOutputPort',true,'MinimumBlobArea',10);
                spmdSend(comIssue,intanIO,coreCom)
                comIssue = spmdReceive(intanIO,coreCom);
                
                if comIssue == 0
                    if debug(frameLabeler)==1; disp('frameLabeler: no comIssue'); end

                    if labelFrames == 1

                        QP = zeros(prod(Dim),2);
                        countISI = 1;
                        for i4 = 1:Dim(1,2)
                            for i5 = 1:Dim(1,1)
                                QP(countISI,:) = [i4,i5]; 
                                countISI = countISI+1;
                            end
                        end
    
                        allCamXY = cell(1,numCam);
                        allCamXY(1,:) = {zeros(1,4,numTarget)};
                    end
                   
                    count = 1;
                    while 1

                        % Wait for frames from camSaver
                        while 1
                            try
                                if spmdProbe(camSaver,videoData)
                                    break
                                else
                                    pause(0.1)
                                end
                            catch
                                continue
                            end
                        end

                        try
                            frames = spmdReceive(camSaver,videoData);

                        catch
                            if debug(frameLabeler)==1; disp('frameLabeler: no frames recieved'); end

                            % Do nothing
                        end

                        if ~isempty(frames)
        
                            framesR = double(imresize(frames,inputSize))/255;
                            
                            if debug(frameLabeler)==1; disp('frameLabeler: loading netCNN'); end

                            YPred = predict(netCNN,framesR);
                            
                            if debug(frameLabeler)==1; disp('frameLabeler: loaded netCNN'); end

                            for ii = 1:numCam
                                for i3 = 1:numTarget
                                        
                                    P = YPred(:,:,i3,ii);
                                    P(P < 0.2) = 0;
                                    P(P > 1) = 1;
                                    mask = logical(P);
                                    [area,centroids] = blobAnalyserCNN(mask);
                                    if isempty(centroids) == 0
                
                                        [~,aMax] = max(area);
                                        xy = round(centroids(aMax,:)); 
                                        xy = RemapPoint(xy,[inputSize(1,1),inputSize(1,2)],Dim,0,[1,1]); 
                
                                        [counts,centers] = hist(P(P > 0),linspace(0.01,1,20)); %#ok<HIST> 
                                        [~,idx] = max(counts);
                                        Con = centers(idx);
                                    else
                                        xy = [nan,nan];
                                        Con = 0;
                                    end
        
                                    allCamXY{1,ii}(count,1:3,i3) = [xy(1,1),xy(1,2),Con];
                                    if count == 1
                                        allCamXY{1,ii}(count,4,i3) = 0;
                                    else
                                        allCamXY{1,ii}(count,4,i3) = pdist([allCamXY{1,ii}(count-1,1:2,i3);allCamXY{1,ii}(count,1:2,i3)],'euclidean');
                                    end
                
                                    if ~any(isnan(xy))
                                        
                                        p = nsidedpoly(1000,'Center',xy,'Radius',6);
                                        shp = alphaShape(p.Vertices);
                                        a = criticalAlpha(shp,'all-points')*2;
                                        shp.Alpha = a; 
                    
                                        IS = inShape(shp,QP);
                                        IS = find(IS == 1);
                                        
                                        for i4 = 1:length(IS) 
                                            
                                            col = QP(IS(i4,1),1);
                                            row = QP(IS(i4,1),2);                        
                                            frames(row,col,:,ii) = CB(i3,:);
                                        end
                                    end     
                                end
                            end
                            count = count+1;
                            spmdSend(camSaver,frames);
                            if debug(frameLabeler)==1; disp('frameLabeler: sent frames'); end

                        else
                            break
                        end                            
                    end
                end
            end
        end
        send(textOut,'Complete.')
    
        if labelFrames == 1
            allCamXY = allCamXY{frameLabeler};
            for i = 1:numCam
    
                allXY = cell(2,numTarget+1);
                allXY(1,1:numTarget) = Targets';
                allXY{1,end} = 'Behavior';
                for ii = 1:numTarget
                    allXY{2,ii} = allCamXY{1,i}(:,:,ii);
                end
                save([seshPathName,'\',WLc{i,3}(1,1:end-4),'_PoseData.mat'],'allXY')
            end
        end
    
        tic
    
        if runAnalysis == 1
            
            send(textOut,'----------')
            disp('Starting analysis');       
    
            listing = returnSubfolder(seshPathName);
            numFolders = size(listing,1);
    
            recInfo = struct;
            for i = 1:numFolders
    
                recInfo(i).file = [listing(i).folder,'\',listing(i).name];
    
                if contains(listing(i).name,'RHS') == 1
                    recInfo(i).system = 'RHS';
                elseif contains(listing(i).name,'RHD') == 1
                    recInfo(i).system = 'RHD';
                elseif contains(listing(i).name,'Debugging') == 1
                    recInfo(i).system = 'RHD';
                end
    
                recInfo(i).fileData(1).port = 'A';
                recInfo(i).fileData(2).port = 'B';
                recInfo(i).fileData(3).port = 'C';
                recInfo(i).fileData(4).port = 'D';
            
                if contains(listing(i).name,'RHS') == 1
            
                    for ii = 1:4
                        if boxRHS(ii,1) > 0
    
                            recInfo(i).fileData(ii).subject = stimParam(1).config(ii).subject;
                            
                            timestamps = cell(sum(activeBox),2);
                            x = 1;
                            y = 0;
                            for i3 = 1:size(currentTimes,1)
    
                                timestamps{i3,1} = currentBlock{i3,1,ii};
                                y = y+currentTimes(i3,1);
                                timestamps{i3,2} = [x,y];
                                x = x+currentTimes(i3,1);
                            end
                            recInfo(i).fileData(ii).blockDuration = timestamps;
    
                            recInfo(i).fileData(ii).stim1_uA = stimParam(2).config(ii).amp; 
                            recInfo(i).fileData(ii).stim1_chan = stimParam(2).config(ii).chan;
                            if any(isnan(stimParam(2).config(ii).chan))
                                recInfo(i).fileData(ii).stim1_type = 'monopole';
                            else
                                recInfo(i).fileData(ii).stim1_type = 'bipole';
                            end
    
                            recInfo(i).fileData(ii).stim2_uA = stimParam(3).config(ii).amp;
                            recInfo(i).fileData(ii).stim2_chan = stimParam(3).config(ii).chan;
                            if any(isnan(stimParam(3).config(ii).chan))
                                recInfo(i).fileData(ii).stim2_type = 'monopole';
                            else
                                recInfo(i).fileData(ii).stim2_type = 'bipole';
                            end
                        end
                    end
                elseif contains(listing(i).name,'RHD') == 1
                    for ii = 1:4
                        if boxRHD(ii,1) > 0
                            %edit%
                            recInfo(i).fileData(ii).subject = stimParam(1).config(ii).subject;
                        end
                    end
                end    
            end
            
            for i = 1:numFolders
            
                if strcmp(recInfo(i).system,'RHD') == 1
                    continue
                end
            
                cd(recInfo(i).file)
            
                % Digital in
                disp('Working on digitalin.dat')
                s = dir([recInfo(i).file,'\digitalin.dat']);
                numSamples = s.bytes/2;
                L = ceil(numSamples/(sF*600)); 
                
                fileID = fopen([recInfo(i).file,'\digitalin.dat']);
                if replaceFile == 1
                    fID = fopen(recInfo(i).file+"\digitalin_1Ch_"+dSF/1000+"KHz_.dat",'w');
                end
            
                fseek(fileID,0,'bof');
                for ii = 1:L
                    temp = fread(fileID,[1,sF*600],'int16');
                    temp = temp(:,1:sF/dSF:end);
                    if replaceFile == 1
                        fwrite(fID,temp,'uint16');
                    end
                end
                fclose(fileID);
    
                if replaceFile == 1                
                    fclose(fID);
                    eval(['delete ',recInfo(i).file,'\digitalin.dat']);
                end
            
                % Stim TS
                disp('Working on stim.dat')
                s = dir([recInfo(i).file,'\stim.dat']);
                numSamples = s.bytes/(2*numChan);
                L = ceil(numSamples/(sF*600));
                stimData = nan(numChan,L*600*dSF);

                fileID = fopen([recInfo(i).file,'\stim.dat']);
                if replaceFile == 1
                    fID = fopen([recInfo(i).file,'\stim_',num2str(numChan),'Ch_',num2str(dSF/1000),'KHz_.dat'],'w');
                end
                
                countISI = 1;
                fseek(fileID,0,'bof');
                wb = waitbar(0,'Working on stim.dat');
                for ii = 1:L
                    
                    temp = fread(fileID,[numChan,sF*600],'int16');
                    temp = temp(:,1:sF/dSF:end);
                    temp(temp > 0) = 1;
                    temp(temp < 0) = 0;

                    if replaceFile == 1
                        fwrite(fID,temp,'int16');
                    end
                    
                    stimData(:,countISI:countISI+size(temp,2)-1) = temp;
                    countISI = countISI+size(temp,2);
                    waitbar(ii/L,wb,'Working on stim.dat');
                end
                idx = find(~isnan(stimData(1,:)));
                stimData = stimData(:,idx);
                close(wb);
                
                fclose(fileID);
                if replaceFile == 1
                    fclose(fID);
                    eval(['delete ',recInfo(i).file,'\stim.dat']);
                end
                
                stimTS = cell(size(activeChan,3),2);
                count = 1;
                for ii = 1:size(activeChan,3)
                    for i3 = 1:size(activeChan,1)
                        if ~isempty(recInfo(i).fileData(ii).subject) && activeChan{i3,3,ii} == 1
                            for i4 = 1:2
                                if any(stimParam(i4+1).config(ii).chan == i3-1) 
                                    temp = stimData(count,:);
                                    idx = find(diff(temp) > 0)+1;
                                    stimTS{ii,i4} = idx';
                                end
                                if i4 == 1
                                    recInfo(i).fileData(ii).stim1_timeStamps = stimTS{ii,i4};
                                elseif i4 == 2
                                    recInfo(i).fileData(ii).stim2_timeStamps = stimTS{ii,i4};
                                end
                            end
                            count = count+1;
                        end
                    end
                end
                clear stimData
            end
            save([seshPathName,'\recInfo.mat'],'recInfo')
            disp('Analysis complete');
            send(textOut,'----------')
        end                                     
    
        if strcmp(copyAction,'Yes') == 1
            
            if I == 1
                copyDir = [copyPathName,'\',Time];
            else
                copyDir = [copyPathName,'\',Time,'_BL'];
            end
            
            disp(['Copying data to ',copyPathName]);
            eval(['mkdir ',copyDir]);
            copyfile(seshPathName,copyDir);
            send(textOut,'----------')
        end

        if stopExp{1} == 1
            break
        end
    end
end
close all
delete(gcp('nocreate'))
disp('Finsished recording');

%%

function [Out] = symsepchar(StrIn,Sym)

    % Takes a string of characters (StrIn) seperated by any special character (Sym)
    % and outputs a double array. ex 'C:\Users\Data.txt' -> [C:\,Users\Data.txt] or '11/30/2016' -> [11,30,2016]

    symcount = 1;
    charcount = 1;
    for ci = 1:length(StrIn)
        if strcmp(StrIn(1,ci),Sym) == 1
            symcount = symcount+1;
            charcount = 1;
            continue
        elseif strcmp(StrIn(1,ci),Sym) == 0 
            Out{1,symcount}(1,charcount) = StrIn(1,ci); %#ok<AGROW>
            charcount = charcount+1;
        end
    end
end

function timeVec = getTime()
    Now = clock; %#ok<CLOCK>
    timeVec = (Now(1,4)*3600)+(Now(1,5)*60)+(Now(1,6));
end

function makeBox(input)
    global closeBox qSend %#ok<GVMIS>

    if ~isempty(input)
        if input ~= 1
            
            qSend = input;
            closeBox = errordlg('Press ok to stop.','Stop Closed Loop','non-modal');
            closeBox.Position = [1278,728,161,60];
            drawnow
        else
            if ~ishandle(closeBox)
                send(qSend,0)
            end
        end
    else
        close(closeBox)
    end
end

function setStim(TCP,enable,config)

    % Set up a channel's stim parameters
    % TCP = Intan TCP object
    % enable = turn stim on or off, 0 = off, 1 = on
    % config = structure with fields:   
        % port = port on Intan: 'a','b','c','d'
        % fKey = F key to trigger stim
        % chan = channel number (base zero), [c1,c2] for bipolar
        % amp = Stim amplitude in uA
        % polarity = leading current, -1 = cathode first, 1 = anode first
        % duration = pulse duration in uS
        % pulseNum = number of pulses
        % period = pulse train period in mS
    
    for i = 1:size(config,2)
        for ii = 1:length(config(i).chan)
            if ~isnan(config(i).chan(ii))

                if config(i).chan(ii) < 10
                    chanStr = [config(i).port,'-00',num2str(config(i).chan(ii))];
                else 
                    chanStr = [config(i).port,'-0',num2str(config(i).chan(ii))];
                end

                if enable == 1              

                    write(TCP,uint8(['set ',chanStr,'.stimenabled true;']));
                    write(TCP,uint8(['set ',chanStr,'.source KeyPressF',num2str(config(i).fKey),';']));
                    write(TCP,uint8(['set ',chanStr,'.FirstPhaseAmplitudeMicroAmps ',num2str(config(i).amp),';']));
                    write(TCP,uint8(['set ',chanStr,'.SecondPhaseAmplitudeMicroAmps ',num2str(config(i).amp),';']));
    
                    if config(i).polarity(ii) == 1
                        write(TCP,uint8(['set ',chanStr,'.Polarity PositiveFirst;']));
                    elseif config(i).polarity(ii) == -1
                        write(TCP,uint8(['set ',chanStr,'.Polarity NegativeFirst;']));
                    end
    
                    write(TCP,uint8(['set ',chanStr,'.FirstPhaseDurationMicroseconds ',num2str(round(config(i).duration/2)),';']));
                    write(TCP,uint8(['set ',chanStr,'.SecondPhaseDurationMicroseconds ',num2str(round(config(i).duration/2)),';']));

                    if config(i).pulseNum == 1
                        write(TCP,uint8(['set ',chanStr,'.PulseOrTrain SinglePulse;']));
                    else
                        write(TCP,uint8(['set ',chanStr,'.PulseOrTrain PulseTrain;']));
                        write(TCP,uint8(['set ',chanStr,'.NumberOfStimPulses ',num2str(config(i).pulseNum),';']));
                        write(TCP,uint8(['set ',chanStr,'.PulseTrainPeriodMicroseconds ',num2str(config(i).period*1000),';']));
                    end
                elseif enable == 0
                    write(TCP,uint8(['set ',chanStr,'.stimenabled false;']));
                end
            end
        end
    end
end
function [amplifierData,timeStamps,offset] = byte2doublefiltfilt(waveformArray,numChan,formatBytesPerBlock,blocksToRead,sampleFreq,downsampleFreq)
    
    % Inputs:
       % waveformArray: TCP stream from Intan TCP connection
       %    size: (1, 1:bytesToRead_hs2(blockCycle,1)) samples
       %    unit: pairs of bytes
       %
       % numChan: total number of channels to be streamed over TCP
       %    unit: integer
       %
       % formatBytesPerBlock: Bytes sent per recording block, always 128
       %  whether Intan RHS or RHD format
       %    unit: integer
       %
       % blockstoRead: changes based on BlockCycle, unknown how this was
       % determined to be 78 for all blocks < 5
       %    unit: integer
       %
       % sampleFreq: sampling frequency of incoming data
       %    unit: Hz
       %
       % downsampleFreq: output sampling frequency desired
       %    unit: Hz
       %
       % useConv: binary flag, signals use of convolutional filter 
       %    unit: true/false

       h = fir1(6, [2/(ops.FullFs/2),450/(ops.FullFs/2)]);
       filter1=dsp.FIRFilter('Numerator',h);


    % Expect first 4 bytes to be TCP Magic Number as uint32, if not, determine the offset.
    for i = 1:length(waveformArray)        
        Bytes = waveformArray(1,i:i+3);
        magicNumber = typecast(uint8(Bytes),'uint32');
        if magicNumber == 0x2ef07a08
            break
        end
    end
    offset = i-1;

    if offset == 0    
        
        % Reshape into 1 block per column
        waveformArray = reshape(waveformArray,[length(waveformArray)/blocksToRead,blocksToRead]);

        % Remove magic numbers
        waveformArray(1:4,:) = [];

        % Reshape into 1 frame per column
        waveformArray = reshape(waveformArray,[size(waveformArray,1)/formatBytesPerBlock,blocksToRead*formatBytesPerBlock]);

        % Downsample Timestamps
        timeStamps = waveformArray(1:4,:);
        waveformArray(1:4,:) = [];
        
        timeStampsOut = [];
        for ii = 1:size(timeStamps,2)
            timeStampsOut(ii)=typecast(uint8(timeStamps(:,ii)),'uint32');
        end

        DStimeStamps = [];
        DStimeStamps = double(timeStampsOut); % no filtering: keep exact Intan sample numbers
        DStimeStamps = downsample(DStimeStamps,sampleFreq/downsampleFreq,0);
        timeStamps=DStimeStamps;

        % Pre-allocate memory
        amplifierData = 32768*ones(numChan,size(waveformArray,2));
        
        % Decode each byte pair into a single measurement
        iAmp = 1;
        for i = 1:2:numChan*2
            for ii = 1:size(waveformArray,2)
                amplifierData(iAmp,ii) = typecast(uint8(waveformArray(i:i+1,ii)'),'uint16');
            end
            iAmp = iAmp+1;
        end
        % amplifierData = 0.195*(amplifierData-32768);  
        % Removed uV conversion to match data loaded from 
        % Intan amplifier .dat when loaded with LoadBinary
        amplifierData = amplifierData-32768;
        

        % Downsample data using filtfilt
        DSamplifierData = [];
        for channel = 1:size(amplifierData, 1)
            data = amplifierData(channel, :);
            filtData = filter1(data);
            filtData = downsample(filtData,sampleFreq/downsampleFreq,0);
            DSamplifierData = [DSamplifierData; filtData];
        end
        amplifierData = DSamplifierData;


       

    else
        amplifierData = [];
        timeStamps = [];
    end

end

function plotFrame(input)   
    global videoOut vidFig vidAx HvidAx %#ok<GVMIS>

    frame = input{1,1};
    numCam = size(frame,4);
    WL = input{1,2};
    iWL = input{1,3};
    
    if videoOut.QueueLength < 10
        if isempty(vidFig) == 1 || ishandle(vidFig) == 0
            vidFig = figure('Name','Closed Loop Video','NumberTitle','off');
            vidAx = cell(1,numCam);
            HvidAx = cell(1,numCam);
    
            for i = 1:numCam
                vidAx{1,i} = subplot(1,numCam,i,'Parent',vidFig);
                HvidAx{1,i} = image(frame(:,:,:,iWL(1,i)),'Parent',vidAx{1,i});
                title(vidAx{1,i},WL{iWL(1,i),3})
            end
        else        
            for i = 1:numCam
                set(HvidAx{1,i},'CData',frame(:,:,:,iWL(1,i)))
            end  
        end
        drawnow
        pause(0.05)
    end
end

function plotData(input)
    global datFig datAx HdatAx %#ok<GVMIS>

    data = input{1,1};
    activeBox = input{1,2};
    numBox = sum(activeBox);
    numChan = size(data,3);
    WL = input{1,3};
    iWL = input{1,4};
    
    if isempty(datFig) == 1 || ishandle(datFig) == 0

        datFig = figure;
        datAx = cell(1,numBox);
        HdatAx = cell(size(data,1),numBox);
        count = 1;
        for i = 1:numChan
            if activeBox(1,i) == 1
             
                datAx{1,count} = subplot(1,numBox,count,'Parent',datFig);
                hold(datAx{1,count},'on')
                for ii = 1:size(data,1)            
                    HdatAx{ii,count} = plot(datAx{1,count},data(ii,:,i));
                end
                hold(datAx{1,count},'off')
                ylim(datAx{1,count},[0,4])
                ylabel(datAx{1,count},'T/D')
                xticks(0:round(size(data,2)/6):size(data,2))
                xticklabels(0:round(size(data,2)/6):size(data,2))
                xlabel(datAx{1,count},'seconds')
                title(datAx{1,count},WL{iWL(1,count),3})

                count = count+1;
            end
        end
    else
        count = 1;
        for i = 1:numChan
            if activeBox(1,i) == 1
                for ii = 1:size(data,1)
                    set(HdatAx{ii,count},'YData',data(ii,:,i))
                end
                count = count+1;
            end
        end
    end
    drawnow
end

function plotLabel(input)
    global labelFig labelAx HlabelAx %#ok<GVMIS>

    data = input{1,1};
    activeBox = input{1,2};
    numBox = sum(activeBox);
    numChan = size(data,1);
    WL = input{1,3};
    iWL = input{1,4};
    
    if isempty(labelFig) == 1 || ishandle(labelFig) == 0

        labelFig = figure;
        labelAx = cell(1,numBox);
        HlabelAx = cell(numBox,1);
        count = 1;
        for i = 1:numChan
            if activeBox(1,i) == 1
             
                labelAx{1,count} = subplot(1,numBox,count,'Parent',labelFig);         
                HlabelAx{count,1} = plot(labelAx{1,count},data(i,:));
                hold(labelAx{1,count},'off')
                ylim(labelAx{1,count},[0,7])
                yticks(0:7)
                yticklabels(0:7)
                ylabel(labelAx{1,count},'Label')
                xticks(0:round(size(data,2)/6):size(data,2))
                xticklabels(0:round(size(data,2)/6):size(data,2))
                xlabel(labelAx{1,count},'seconds')
                title(labelAx{1,count},WL{iWL(1,count),3})

                count = count+1;
            end
        end
    else
        count = 1;
        for i = 1:numChan
            if activeBox(1,i) == 1
                set(HlabelAx{count,1},'YData',data(i,:))
                count = count+1;
            end
        end
    end
    drawnow
end

% Function to remap coordinates when image size is changed
function [Out] = RemapPoint(Points,SizeIn,SizeOut,RotAngle,FixedPoint)
    
    Out = zeros(size(Points,1),2);

    for i = 1:size(Points,1)
        
        point = Points(i,:);
        if all(point > 0) && all(point ~= FixedPoint)
            Loc = zeros(SizeIn(1,1),SizeIn(1,2));
            Loc(point(1,2),point(1,1)) = 1;
    
            if any(SizeIn ~= SizeOut)
                Loc = imresize(Loc,SizeOut);
                [M,mLoc] = max(Loc,[],1);
                [~,mLoc2] = max(M);
                Loc(mLoc(1,mLoc2),mLoc2) = 1;
                Loc(Loc < 1) = 0;
            end
            if RotAngle > 0
                Loc = imrotate(Loc,RotAngle);
            end
            [Out(i,2),Out(i,1)] = find(Loc == 1);
        else
            Out(i,:) = 0;
        end
    end
end

function [Out] = returnSubfolder(dirIn)

    Out = dir(dirIn);
    dirRemove = false(length({Out.name}),1);
    for i = 1:length({Out.name})
        if strcmp(Out(i).name,'.') == 1 || strcmp(Out(i).name,'..') == 1 || Out(i).isdir == 0
            dirRemove(i,1) = true;
        end
    end
    Out(dirRemove) = [];
end

function [wt,freqlist,psi_array] = sm_wavelet(x,Fs,freqlist)

    % Inputs:
    % x = signal to be analyzed
    % Fs = sampling frequency
    % freqlist = list of frequencies at which to compute wt (optional) (or set to [] for automatic definition)
    % Outputs:
    % wt = time-frequency image
    % freqlist = useful in case of automatic definition of frequencies
    % psi_array = array of analysis functions (complex values)
    
    x = x(:);
    n = length(x);
    sigma2 = 1;
    xi = 5;
    tolerance = 0.5;
    omega = [(0:n/2) (-ceil(n/2)+1:-1)].*Fs/n;
    omega = omega(:);
    fftx = fft(x);   

    mincenterfreq = 2*tolerance*sqrt(sigma2)*Fs*xi./n;
    maxcenterfreq = Fs*xi/(xi+tolerance/sqrt(sigma2));

    s_array = xi./freqlist;
    minscale = xi./maxcenterfreq;
    maxscale = xi./mincenterfreq;

    freq =  (omega*s_array-xi);
    Psi = bsxfun(@times,realpow(4.*pi.*sigma2,1/4)*sqrt(s_array),exp(-sigma2/2*realpow(freq,2)));

    wt = ifft(bsxfun(@times,Psi,fftx),[],1);
    wt(:,s_array(:)'<minscale | s_array(:)' > maxscale) = 0;
    psi_array = ifft(Psi);
end