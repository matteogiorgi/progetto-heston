% MAIN  Punto di ingresso del progetto: test ed esperimenti.
%
% Si lancia dalla radice del progetto:
% MATLAB: >> main
% Octave: $ octave --no-gui main.m

clear;
close all;
radice = fileparts(mfilename('fullpath'));
addpath(fullfile(radice, 'src'), fullfile(radice, 'test'), fullfile(radice, 'exp'));

test_tutti();

exp01_limite_k();
exp02_taglio();
