function [trlTable] = fixMarkers(cfg)
%UNTITLED4 Summary of this function goes here
%   Detailed explanation goes here
    trlTable = cfg.trlTable;
    ID = cfg.ID;
    if strcmp(ID,'d47')
        %'1Tapping '	'2Solo '	'3Training P1 '	'4Solo Tempo P1 '	'5Tapping '	'6Solo '	'7Training P2 '
        %'8Solo Tempo P2 '	'9Dyad '	'10Dyad Assymetric P1 '	'11Dyad Assymetric P2 '	'12Dyad Tempo '
        %'13Dyad Tempo '	'14Dyad Assymetric P2 '	'15Dyad '	'16Dyad Assymetric P1 '	'17Solo Tempo P2 '
        %'18Solo Tempo P1 '	'19Trail '	'20Conversation '	'21Dyadic Free Assoc 1 '	'22Dyadic Free Assoc 2 '

        trlTable.P(1) = "P1";
        trlTable.P(2) = "P1";
        trlTable.P(5:7) = "P2";
        trlTable.P(19) = "Dyad";
        trlTable.type(10) = "Assymetric P1";
        trlTable.type(11) = "Assymetric P2";
        trlTable.type(19) = "Trail";
        trlTable.type(14) = "Assymetric P2";
        trlTable.type(16) = "Assymetric P2";
    end
end