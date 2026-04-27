DefineConstant[ mm = {0.001, Label "conversion", Path "Gmsh/Parameters"}];
DefineConstant[ sm_b_off = {(6.1000)*mm, Label "offset between shell and bias magnets", Path "Gmsh/Parameters"}];
DefineConstant[ sm_c_off = {(0.2)*mm, Label "offset between shell magnet and coil", Path "Gmsh/Parameters"}];


//SHELL MAGNET############################################################################################################################################################################
DefineConstant[ s_mag_h = {4.2*mm, Label "height of the shell magnet", Path "Gmsh/Parameters"}];
DefineConstant[ core_r = {7.7/2*mm, Label "radius of the core", Path "Gmsh/Parameters"}];
DefineConstant[ i_sect_r = {3.9*mm, Label "inner radius of the sectors", Path "Gmsh/Parameters"}];
DefineConstant[ o_sect_r = {6.4*mm, Label "outer radius of the sectors", Path "Gmsh/Parameters"}];
DefineConstant[ sina = {0.0087265354983739, Label "sin(0.5°)", Path "Gmsh/Parameters"}];
DefineConstant[ cosa = {0.9999619230641713, Label "cos(0.5°)", Path "Gmsh/Parameters"}];
DefineConstant[ sinb = {0.7009092642998509, Label "sin(44.5°)", Path "Gmsh/Parameters"}];
DefineConstant[ cosb = {0.7132504491541816, Label "cos(44.5°)", Path "Gmsh/Parameters"}];
DefineConstant[ shell_res = {0.15*mm, Label "resolution of the shell magnet", Path "Gmsh/Parameters"}];
DefineConstant[ shell_center_res = {.3*mm, Label "inner resolution of the shell magnet", Path "Gmsh/Parameters"}];
DefineConstant[ cosc = {0.9238795325112867, Label "sin(44.5°)", Path "Gmsh/Parameters"}];
DefineConstant[ sinc = {0.3826834323650898, Label "cos(44.5°)", Path "Gmsh/Parameters"}];

Point(1) = {0., 0., sm_c_off/2,shell_res};
Point(2) = {core_r, 0., sm_c_off/2,shell_res};
Point(3) = {-core_r, 0., sm_c_off/2,shell_res};
Point(4) = {0., 0., sm_c_off/2+s_mag_h,shell_res};
Point(5) = {core_r, 0., sm_c_off/2+s_mag_h,shell_res};
Point(6) = {-core_r, 0., sm_c_off/2+s_mag_h,shell_res};

Point(7) = {i_sect_r*cosa, i_sect_r*sina, sm_c_off/2,shell_res};
Point(8) = {i_sect_r*cosa, -i_sect_r*sina, sm_c_off/2,shell_res};
Point(9) = {o_sect_r*cosa, o_sect_r*sina, sm_c_off/2,shell_res};
Point(10) = {o_sect_r*cosa, -o_sect_r*sina, sm_c_off/2,shell_res};

Point(11) = {-i_sect_r*cosa, i_sect_r*sina, sm_c_off/2,shell_res};
Point(12) = {-i_sect_r*cosa, -i_sect_r*sina, sm_c_off/2,shell_res};
Point(13) = {-o_sect_r*cosa, o_sect_r*sina, sm_c_off/2,shell_res};
Point(14) = {-o_sect_r*cosa, -o_sect_r*sina, sm_c_off/2,shell_res};

Point(15) = {i_sect_r*sina, i_sect_r*cosa, sm_c_off/2,shell_res};
Point(16) = {-i_sect_r*sina, i_sect_r*cosa, sm_c_off/2,shell_res};
Point(17) = {o_sect_r*sina, o_sect_r*cosa, sm_c_off/2,shell_res};
Point(18) = {-o_sect_r*sina, o_sect_r*cosa, sm_c_off/2,shell_res};

Point(19) = {i_sect_r*sina, -i_sect_r*cosa, sm_c_off/2,shell_res};
Point(20) = {-i_sect_r*sina, -i_sect_r*cosa, sm_c_off/2,shell_res};
Point(21) = {o_sect_r*sina, -o_sect_r*cosa, sm_c_off/2,shell_res};
Point(22) = {-o_sect_r*sina, -o_sect_r*cosa, sm_c_off/2,shell_res};

Point(23) = {i_sect_r*cosb, i_sect_r*sinb, sm_c_off/2,shell_res};
Point(24) = {i_sect_r*cosb, -i_sect_r*sinb, sm_c_off/2,shell_res};
Point(25) = {o_sect_r*cosb, o_sect_r*sinb, sm_c_off/2,shell_res};
Point(26) = {o_sect_r*cosb, -o_sect_r*sinb, sm_c_off/2,shell_res};

Point(27) = {-i_sect_r*cosb, i_sect_r*sinb, sm_c_off/2,shell_res};
Point(28) = {-i_sect_r*cosb, -i_sect_r*sinb, sm_c_off/2,shell_res};
Point(29) = {-o_sect_r*cosb, o_sect_r*sinb, sm_c_off/2,shell_res};
Point(30) = {-o_sect_r*cosb, -o_sect_r*sinb, sm_c_off/2,shell_res};

Point(31) = {i_sect_r*sinb, i_sect_r*cosb, sm_c_off/2,shell_res};
Point(32) = {-i_sect_r*sinb, i_sect_r*cosb, sm_c_off/2,shell_res};
Point(33) = {o_sect_r*sinb, o_sect_r*cosb, sm_c_off/2,shell_res};
Point(34) = {-o_sect_r*sinb, o_sect_r*cosb, sm_c_off/2,shell_res};

Point(35) = {i_sect_r*sinb, -i_sect_r*cosb, sm_c_off/2,shell_res};
Point(36) = {-i_sect_r*sinb, -i_sect_r*cosb, sm_c_off/2,shell_res};
Point(37) = {o_sect_r*sinb, -o_sect_r*cosb, sm_c_off/2,shell_res};
Point(38) = {-o_sect_r*sinb, -o_sect_r*cosb, sm_c_off/2,shell_res};

Point(39) = {i_sect_r*cosa, i_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};
Point(40) = {i_sect_r*cosa, -i_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};
Point(41) = {o_sect_r*cosa, o_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};
Point(42) = {o_sect_r*cosa, -o_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};

Point(43) = {-i_sect_r*cosa, i_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};
Point(44) = {-i_sect_r*cosa, -i_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};
Point(45) = {-o_sect_r*cosa, o_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};
Point(46) = {-o_sect_r*cosa, -o_sect_r*sina, sm_c_off/2+s_mag_h,shell_res};

Point(47) = {i_sect_r*sina, i_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};
Point(48) = {-i_sect_r*sina, i_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};
Point(49) = {o_sect_r*sina, o_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};
Point(50) = {-o_sect_r*sina, o_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};

Point(51) = {i_sect_r*sina, -i_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};
Point(52) = {-i_sect_r*sina, -i_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};
Point(53) = {o_sect_r*sina, -o_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};
Point(54) = {-o_sect_r*sina, -o_sect_r*cosa, sm_c_off/2+s_mag_h,shell_res};

Point(55) = {i_sect_r*cosb, i_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};
Point(56) = {i_sect_r*cosb, -i_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};
Point(57) = {o_sect_r*cosb, o_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};
Point(58) = {o_sect_r*cosb, -o_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};

Point(59) = {-i_sect_r*cosb, i_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};
Point(60) = {-i_sect_r*cosb, -i_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};
Point(61) = {-o_sect_r*cosb, o_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};
Point(62) = {-o_sect_r*cosb, -o_sect_r*sinb, sm_c_off/2+s_mag_h,shell_res};

Point(63) = {i_sect_r*sinb, i_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};
Point(64) = {-i_sect_r*sinb, i_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};
Point(65) = {o_sect_r*sinb, o_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};
Point(66) = {-o_sect_r*sinb, o_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};

Point(67) = {i_sect_r*sinb, -i_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};
Point(68) = {-i_sect_r*sinb, -i_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};
Point(69) = {o_sect_r*sinb, -o_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};
Point(70) = {-o_sect_r*sinb, -o_sect_r*cosb, sm_c_off/2+s_mag_h,shell_res};

/*Point(271) = {0., 0., sm_c_off/2+s_mag_h/2, shell_center_res};

Point(272) = {(i_sect_r+o_sect_r)/2*cosc, (i_sect_r+o_sect_r)/2*sinc, sm_c_off/2+s_mag_h/2, shell_center_res};
Point(273) = {(i_sect_r+o_sect_r)/2*sinc, (i_sect_r+o_sect_r)/2*cosc, sm_c_off/2+s_mag_h/2, shell_center_res};
Point(274) = {-(i_sect_r+o_sect_r)/2*sinc, (i_sect_r+o_sect_r)/2*cosc, sm_c_off/2+s_mag_h/2, shell_center_res};
Point(275) = {-(i_sect_r+o_sect_r)/2*cosc, (i_sect_r+o_sect_r)/2*sinc, sm_c_off/2+s_mag_h/2, shell_center_res};

Point(276) = {-(i_sect_r+o_sect_r)/2*cosc, -(i_sect_r+o_sect_r)/2*sinc, sm_c_off/2+s_mag_h/2, shell_center_res};
Point(277) = {-(i_sect_r+o_sect_r)/2*sinc, -(i_sect_r+o_sect_r)/2*cosc, sm_c_off/2+s_mag_h/2, shell_center_res};
Point(278) = {(i_sect_r+o_sect_r)/2*sinc, -(i_sect_r+o_sect_r)/2*cosc, sm_c_off/2+s_mag_h/2, shell_center_res};
Point(279) = {(i_sect_r+o_sect_r)/2*cosc, -(i_sect_r+o_sect_r)/2*sinc, sm_c_off/2+s_mag_h/2, shell_center_res};
*/
Circle(1) = {6, 4, 5};
Circle(2) = {5, 4, 6};
Circle(3) = {3, 1, 2};
Circle(4) = {2, 1, 3};
Line(5) = {61, 59};
Line(6) = {66, 64};
Line(7) = {45, 43};
Line(8) = {46, 44};
Line(9) = {50, 48};
Line(10) = {47, 49};
Line(11) = {63, 65};
Line(12) = {55, 57};
Line(13) = {40, 42};
Line(14) = {41, 39};
Line(15) = {56, 58};
Line(16) = {69, 67};
Line(17) = {51, 53};
Line(18) = {54, 52};
Line(19) = {68, 70};
Line(20) = {62, 60};
Line(21) = {38, 36};
Line(22) = {30, 28};
Line(23) = {14, 12};
Line(24) = {11, 13};
Line(25) = {32, 34};
Line(26) = {27, 29};
Line(27) = {16, 18};
Line(28) = {17, 15};
Line(29) = {23, 25};
Line(30) = {33, 31};
Line(31) = {8, 10};
Line(32) = {7, 9};
Line(33) = {24, 26};
Line(34) = {37, 35};
Line(35) = {21, 19};
Line(36) = {20, 22};
Circle(37) = {38, 1, 22};
Circle(38) = {21, 1, 37};
Circle(39) = {26, 1, 10};
Circle(40) = {9, 1, 25};
Circle(41) = {33, 1, 17};
Circle(42) = {18, 1, 34};
Circle(43) = {29, 1, 13};
Circle(44) = {14, 1, 30};
Circle(45) = {57, 4, 41};
Circle(46) = {42, 4, 58};
Circle(47) = {69, 4, 53};
Circle(48) = {54, 4, 70};
Circle(49) = {62, 4, 46};
Circle(50) = {45, 4, 61};
Circle(51) = {66, 4, 50};
Circle(52) = {49, 4, 65};
Circle(53) = {64, 4, 48};
Circle(54) = {47, 4, 63};
Circle(55) = {55, 4, 39};
Circle(56) = {40, 4, 56};
Circle(57) = {67, 4, 51};
Circle(58) = {52, 4, 68};
Circle(59) = {60, 4, 44};
Circle(60) = {43, 4, 59};
Circle(61) = {20, 1, 36};
Circle(62) = {28, 1, 12};
Circle(63) = {11, 1, 27};
Circle(64) = {32, 1, 16};
Circle(65) = {15, 1, 31};
Circle(66) = {23, 1, 7};
Circle(67) = {8, 1, 24};
Circle(68) = {35, 1, 19};
Line(69) = {10, 42};
Line(70) = {41, 9};
Line(71) = {8, 40};
Line(72) = {39, 7};
Line(73) = {2, 5};
Line(74) = {26, 58};
Line(75) = {69, 37};
Line(76) = {35, 67};
Line(77) = {56, 24};
Line(78) = {21, 53};
Line(79) = {54, 22};
Line(80) = {19, 51};
Line(81) = {52, 20};
Line(82) = {36, 68};
Line(83) = {60, 28};
Line(84) = {12, 44};
Line(85) = {6, 3};
Line(86) = {11, 43};
Line(87) = {27, 59};
Line(88) = {64, 32};
Line(89) = {30, 62};
Line(90) = {70, 38};
Line(91) = {14, 46};
Line(92) = {45, 13};
Line(93) = {29, 61};
Line(94) = {66, 34};
Line(95) = {48, 16};
Line(96) = {15, 47};
Line(97) = {65, 33};
Line(98) = {25, 57};
Line(99) = {31, 63};
Line(100) = {55, 23};
Line(101) = {18, 50};
Line(102) = {49, 17};
Line Loop(103) = {6, 53, -9, -51};
Plane Surface(104) = {103};
Line Loop(105) = {10, 52, -11, -54};
Plane Surface(106) = {105};
Line Loop(107) = {45, 14, -55, 12};
Plane Surface(108) = {107};
Line Loop(109) = {13, 46, -15, -56};
Plane Surface(110) = {109};
Line Loop(111) = {16, 57, 17, -47};
Plane Surface(112) = {111};
Line Loop(113) = {18, 58, 19, -48};
Plane Surface(114) = {113};
Line Loop(115) = {59, -8, -49, 20};
Plane Surface(116) = {115};
Line Loop(117) = {60, -5, -50, 7};
Plane Surface(118) = {117};
Line Loop(119) = {2, 1};
Plane Surface(120) = {119};
Line Loop(121) = {36, -37, 21, -61};
Plane Surface(122) = {121};
Line Loop(123) = {22, 62, -23, 44};
Plane Surface(124) = {123};
Line Loop(125) = {63, 26, 43, -24};
Plane Surface(126) = {125};
Line Loop(127) = {64, 27, 42, -25};
Plane Surface(128) = {127};
Line Loop(129) = {28, 65, -30, 41};
Plane Surface(130) = {129};
Line Loop(131) = {66, 32, 40, -29};
Plane Surface(132) = {131};
Line Loop(133) = {31, -39, -33, -67};
Plane Surface(134) = {133};
Line Loop(135) = {38, 34, 68, -35};
Plane Surface(136) = {135};
Line Loop(137) = {35, 80, 17, -78};
Plane Surface(138) = {137};
Line Loop(139) = {36, -79, 18, 81};
Plane Surface(140) = {139};
Line Loop(141) = {16, -76, -34, -75};
Plane Surface(142) = {141};
Line Loop(143) = {15, -74, -33, -77};
Plane Surface(144) = {143};
Line Loop(145) = {13, -69, -31, 71};
Plane Surface(146) = {145};
Line Loop(147) = {14, 72, 32, -70};
Plane Surface(148) = {147};
Line Loop(149) = {11, 97, 30, 99};
Plane Surface(150) = {149};
Line Loop(151) = {12, -98, -29, -100};
Plane Surface(152) = {151};
Line Loop(153) = {9, 95, 27, 101};
Plane Surface(154) = {153};
Line Loop(155) = {10, 102, 28, 96};
Plane Surface(156) = {155};
Line Loop(157) = {5, -87, 26, 93};
Plane Surface(158) = {157};
Line Loop(159) = {6, 88, 25, -94};
Plane Surface(160) = {159};
Line Loop(161) = {7, -86, 24, -92};
Plane Surface(162) = {161};
Line Loop(163) = {8, -84, -23, 91};
Plane Surface(164) = {163};
Line Loop(165) = {19, 90, 21, 82};
Plane Surface(166) = {165};
Line Loop(167) = {83, -22, 89, 20};
Plane Surface(168) = {167};
Line Loop(169) = {58, -82, -61, -81};
Ruled Surface(170) = {169};
Line Loop(171) = {59, -84, -62, -83};
Ruled Surface(172) = {171};
Line Loop(173) = {60, -87, -63, 86};
Ruled Surface(174) = {173};
Line Loop(175) = {88, 64, -95, -53};
Ruled Surface(176) = {175};
Line Loop(177) = {54, -99, -65, 96};
Ruled Surface(178) = {177};
Line Loop(179) = {55, 72, -66, -100};
Ruled Surface(180) = {179};
Line Loop(181) = {56, 77, -67, 71};
Ruled Surface(182) = {181};
Line Loop(183) = {76, 57, -80, -68};
Ruled Surface(184) = {183};
Line Loop(185) = {1, -73, -3, -85};
Ruled Surface(186) = {185};
Line Loop(187) = {73, 2, 85, -4};
Ruled Surface(188) = {187};
Line Loop(189) = {50, -93, 43, -92};
Ruled Surface(190) = {189};
Line Loop(191) = {51, -101, 42, -94};
Ruled Surface(192) = {191};
Line Loop(193) = {52, 97, 41, -102};
Ruled Surface(194) = {193};
Line Loop(195) = {45, 70, 40, 98};
Ruled Surface(196) = {195};
Line Loop(197) = {69, 46, -74, 39};
Ruled Surface(198) = {197};
Line Loop(199) = {75, -38, 78, -47};
Ruled Surface(200) = {199};
Line Loop(201) = {79, -37, -90, -48};
Ruled Surface(202) = {201};
Line Loop(203) = {49, -91, 44, 89};
Ruled Surface(204) = {203};
Line Loop(205) = {3, 4};
Plane Surface(206) = {205};
Surface Loop(207) = {108, 196, 148, 180, 132, 152};
Volume(208) = {207};
Surface Loop(209) = {106, 156, 194, 150, 130, 178};
Volume(210) = {209};
Surface Loop(211) = {104, 160, 176, 128, 154, 192};
Volume(212) = {211};
Surface Loop(213) = {118, 174, 158, 126, 190, 162};
Volume(214) = {213};
Surface Loop(215) = {116, 172, 164, 124, 168, 204};
Volume(216) = {215};
Surface Loop(217) = {114, 140, 122, 202, 166, 170};
Volume(218) = {217};
Surface Loop(219) = {112, 142, 184, 138, 136, 200};
Volume(220) = {219};
Surface Loop(221) = {110, 146, 198, 144, 134, 182};
Volume(222) = {221};
Surface Loop(223) = {120, 188, 186, 206};
Volume(224) = {223};


//Physical Point(224) = {274, 275, 276, 277, 278, 279, 272, 273, 271};

Physical Surface(1) = {104};
Physical Surface(2) = {106};
Physical Surface(3) = {108};
Physical Surface(4) = {110};
Physical Surface(5) = {112};
Physical Surface(6) = {114};
Physical Surface(7) = {116};
Physical Surface(8) = {118};
Physical Surface(9) = {120};
Physical Surface(10) = {122};
Physical Surface(11) = {124};
Physical Surface(12) = {126};
Physical Surface(13) = {128};
Physical Surface(14) = {130};
Physical Surface(15) = {132};
Physical Surface(16) = {134};
Physical Surface(17) = {136};
Physical Surface(18) = {138};
Physical Surface(19) = {140};
Physical Surface(20) = {142};
Physical Surface(21) = {144};
Physical Surface(22) = {146};
Physical Surface(23) = {148};
Physical Surface(24) = {150};
Physical Surface(25) = {152};
Physical Surface(26) = {154};
Physical Surface(27) = {156};
Physical Surface(28) = {158};
Physical Surface(29) = {160};
Physical Surface(30) = {162};
Physical Surface(31) = {164};
Physical Surface(32) = {166};
Physical Surface(33) = {168};
Physical Surface(34) = {170};
Physical Surface(35) = {172};
Physical Surface(36) = {174};
Physical Surface(37) = {176};
Physical Surface(38) = {178};
Physical Surface(39) = {180};
Physical Surface(40) = {182};
Physical Surface(41) = {184};
Physical Surface(42) = {186};
Physical Surface(43) = {188};
Physical Surface(44) = {190};
Physical Surface(45) = {192};
Physical Surface(46) = {194};
Physical Surface(47) = {196};
Physical Surface(48) = {198};
Physical Surface(49) = {200};
Physical Surface(50) = {202};
Physical Surface(51) = {204};
Physical Surface(52) = {206};


Physical Volume(1)={224};
Physical Volume(2)={208};
Physical Volume(3)={210};
Physical Volume(4)={212};
Physical Volume(5)={214};
Physical Volume(6)={216};
Physical Volume(7)={218};
Physical Volume(8)={220};
Physical Volume(9)={222};






//COIL############################################################################################################################################################################
DefineConstant[ coil_h = {3.2*mm, Label "height of coil", Path "Gmsh/Parameters"}];
DefineConstant[ i_coil_r = {2.2*mm, Label "inner radius of the coil", Path "Gmsh/Parameters"}];
DefineConstant[ o_coil_r = {7*mm, Label "outer radius of the coil", Path "Gmsh/Parameters"}];
DefineConstant[ coil_res = {0.2*mm, Label "resolution of the coil", Path "Gmsh/Parameters"}];
DefineConstant[ coil_center_res = {.3*mm, Label "inner resolution of the coil", Path "Gmsh/Parameters"}];



Point(1000) = {0., 0., -sm_c_off/2,coil_res};
Point(1001) = {i_coil_r, 0., -sm_c_off/2,coil_res};
Point(1002) = {-i_coil_r, 0., -sm_c_off/2,coil_res};
Point(1003) = {0., 0., -sm_c_off/2-coil_h,coil_res};
Point(1004) = {i_coil_r, 0., -sm_c_off/2-coil_h,coil_res};
Point(1005) = {-i_coil_r, 0., -sm_c_off/2-coil_h,coil_res};
Point(1006) = {o_coil_r, 0., -sm_c_off/2,coil_res};
Point(1007) = {-o_coil_r, 0., -sm_c_off/2,coil_res};
Point(1008) = {o_coil_r, 0., -sm_c_off/2-coil_h,coil_res};
Point(1009) = {-o_coil_r, 0., -sm_c_off/2-coil_h,coil_res};

/*Point(1040) = {0., 0., -sm_c_off/2-coil_h/4,coil_center_res};
Point(1041) = {i_coil_r+(o_coil_r-i_coil_r)/4, 0., -sm_c_off/2-coil_h/4,coil_center_res};
Point(1042) = {-(i_coil_r+(o_coil_r-i_coil_r)/4), 0., -sm_c_off/2-coil_h/4,coil_center_res};
Circle(1043) = {1041, 1040, 1042};
Circle(1044) = {1042, 1040, 1041};
Point(1046) = {i_coil_r+(o_coil_r-i_coil_r)*3/4, 0., -sm_c_off/2-coil_h/4,coil_center_res};
Point(1047) = {-(i_coil_r+(o_coil_r-i_coil_r)*3/4), 0., -sm_c_off/2-coil_h/4,coil_center_res};
Circle(1048) = {1046, 1040, 1047};
Circle(1049) = {1047, 1040, 1046};

Point(1050) = {0., 0., -sm_c_off/2-coil_h*3/4,coil_center_res};
Point(1051) = {i_coil_r+(o_coil_r-i_coil_r)/4, 0., -sm_c_off/2-coil_h*3/4,coil_center_res};
Point(1052) = {-(i_coil_r+(o_coil_r-i_coil_r)/4), 0., -sm_c_off/2-coil_h*3/4,coil_center_res};
Circle(1053) = {1051, 1050, 1052};
Circle(1054) = {1052, 1050, 1051};
Point(1056) = {i_coil_r+(o_coil_r-i_coil_r)*3/4, 0., -sm_c_off/2-coil_h*3/4,coil_center_res};
Point(1057) = {-(i_coil_r+(o_coil_r-i_coil_r)*3/4), 0., -sm_c_off/2-coil_h*3/4,coil_center_res};
Circle(1058) = {1056, 1050, 1057};
Circle(1059) = {1057, 1050, 1056};
*/
Line(1010) = {1006, 1008};
Line(1011) = {1007, 1009};
Line(1012) = {1002, 1005};
Line(1013) = {1001, 1004};
Circle(1014) = {1007, 1000, 1006};
Circle(1015) = {1006, 1000, 1007};
Circle(1016) = {1009, 1003, 1008};
Circle(1017) = {1008, 1003, 1009};
Circle(1018) = {1004, 1003, 1005};
Circle(1019) = {1005, 1003, 1004};
Circle(1020) = {1001, 1000, 1002};
Circle(1021) = {1002, 1000, 1001};
Line Loop(1022) = {1014, 1015};
Line Loop(1023) = {1021, 1020};
Plane Surface(1024) = {1022, 1023};
Line Loop(1025) = {1016, 1017};
Line Loop(1026) = {1019, 1018};
Plane Surface(1027) = {1025, 1026};
Line Loop(1028) = {1014, 1010, -1016, -1011};
Ruled Surface(1029) = {1028};
Line Loop(1030) = {1010, 1017, -1011, -1015};
Ruled Surface(1031) = {1030};
Line Loop(1032) = {1013, -1019, -1012, 1021};
Ruled Surface(1033) = {1032};
Line Loop(1034) = {1020, 1012, -1018, -1013};
Ruled Surface(1035) = {1034};

Surface Loop(1036) = {1029, 1024, 1031, 1027, 1035, 1033};
Volume(1037) = {1036};


Physical Surface(1001) = {1024};
Physical Surface(1002) = {1027};
Physical Surface(1003) = {1029};
Physical Surface(1004) = {1031};
Physical Surface(1005) = {1033};
Physical Surface(1006) = {1035};


Physical Volume(10) = {1037};

//Physical Point(1038) = {1041, 1056, 1046, 1051, 1052, 1042, 1047, 1057};

//BIAS MAGNET############################################################################################################################################################################
DefineConstant[ bias_h = {2*mm, Label "height of the bias magnet", Path "Gmsh/Parameters"}];
DefineConstant[ i_bias_r = {0.75*mm, Label "inner radius of the bias", Path "Gmsh/Parameters"}];
DefineConstant[ o_bias_r = {1.5*mm, Label "outer radius of the bias", Path "Gmsh/Parameters"}];
DefineConstant[ bias_res = {0.15*mm, Label "resolution of the bias", Path "Gmsh/Parameters"}];
DefineConstant[ bias_center_res = {.2*mm, Label "inner resolution of the bias magnet", Path "Gmsh/Parameters"}];



Point(2000) = {0., 0., +sm_c_off/2-sm_b_off,bias_res};
Point(2001) = {i_bias_r, 0., +sm_c_off/2-sm_b_off,bias_res};
Point(2002) = {-i_bias_r, 0., +sm_c_off/2-sm_b_off,bias_res};
Point(2003) = {0., 0., +sm_c_off/2-sm_b_off-bias_h,bias_res};
Point(2004) = {i_bias_r, 0., +sm_c_off/2-sm_b_off-bias_h,bias_res};
Point(2005) = {-i_bias_r, 0., +sm_c_off/2-sm_b_off-bias_h,bias_res};
Point(2006) = {o_bias_r, 0., +sm_c_off/2-sm_b_off,bias_res};
Point(2007) = {-o_bias_r, 0., +sm_c_off/2-sm_b_off,bias_res};
Point(2008) = {o_bias_r, 0., +sm_c_off/2-sm_b_off-bias_h,bias_res};
Point(2009) = {-o_bias_r, 0., +sm_c_off/2-sm_b_off-bias_h,bias_res};

/*Point(2010) = {0., 0., +sm_c_off/2-sm_b_off-bias_h/2,bias_center_res};
Point(2011) = {(i_bias_r+o_bias_r)/2, 0., +sm_c_off/2-sm_b_off-bias_h/2,bias_center_res};
Point(2012) = {-(i_bias_r+o_bias_r)/2, 0., +sm_c_off/2-sm_b_off-bias_h/2,bias_center_res};
Circle(2013) = {2011, 2010, 2012};
Circle(2014) = {2012, 2010, 2011};
*/
Circle(2038) = {2006, 2000, 2007};
Circle(2039) = {2007, 2000, 2006};
Circle(2040) = {2001, 2000, 2002};
Circle(2041) = {2002, 2000, 2001};
Circle(2042) = {2008, 2003, 2009};
Circle(2043) = {2009, 2003, 2008};
Circle(2044) = {2004, 2003, 2005};
Circle(2045) = {2005, 2003, 2004};
Line(2046) = {2007, 2009};
Line(2047) = {2002, 2005};
Line(2048) = {2001, 2004};
Line(2049) = {2006, 2008};



Line Loop(2050) = {2040, 2047, -2044, -2048};
Ruled Surface(2051) = {2050};
Line Loop(2052) = {2047, 2045, -2048, -2041};
Ruled Surface(2053) = {2052};
Line Loop(2054) = {2039, 2049, -2043, -2046};
Ruled Surface(2055) = {2054};
Line Loop(2056) = {2049, 2042, -2046, -2038};
Ruled Surface(2057) = {2056};
Line Loop(2058) = {2038, 2039};
Line Loop(2059) = {2040, 2041};
Plane Surface(2060) = {2058, 2059};
Line Loop(2061) = {2042, 2043};
Line Loop(2062) = {2045, 2044};
Plane Surface(2063) = {2061, 2062};
Surface Loop(2064) = {2055, 2060, 2057, 2063, 2051, 2053};
Volume(2065) = {2064};



Physical Surface(2001) = {2051};
Physical Surface(2002) = {2053};
Physical Surface(2003) = {2055};
Physical Surface(2004) = {2057};
Physical Surface(2005) = {2060};
Physical Surface(2006) = {2063};


Physical Volume(11) = {2065};

//Physical Point(2066) = {2011, 2012};




//MAXWELL SURFACE############################################################################################################################################################################
DefineConstant[ max_r = {15*mm, Label "radius of the maxwell surface", Path "Gmsh/Parameters"}];
DefineConstant[ i_max_res = {0.15*mm, Label "inner resolution of the maxwell surface", Path "Gmsh/Parameters"}];
DefineConstant[ o_max_res = {2*mm, Label "outer resolution of the maxwell surface", Path "Gmsh/Parameters"}];

Point(3000) = {0,0,0,i_max_res};
Point(3001) = {o_coil_r,0,0,i_max_res};
Point(3002) = {-o_coil_r,0,0,i_max_res};
Point(3003) = {max_r,0,0,o_max_res};
Point(3004) = {-max_r,0,0,o_max_res};
Point(3005) = {0,max_r,0,o_max_res};
Point(3006) = {0,-max_r,0,o_max_res};
Point(3007) = {0,0,max_r,o_max_res};
Point(3008) = {0,0,-max_r,o_max_res};
Circle(3066) = {3002, 3000, 3001};
Circle(3067) = {3001, 3000, 3002};
Circle(3068) = {3004, 3000, 3006};
Circle(3069) = {3006, 3000, 3003};
Circle(3070) = {3003, 3000, 3005};
Circle(3071) = {3005, 3000, 3004};
Circle(3072) = {3008, 3000, 3006};
Circle(3073) = {3006, 3000, 3007};
Circle(3074) = {3007, 3000, 3005};
Circle(3075) = {3005, 3000, 3008};
Circle(3076) = {3003, 3000, 3007};
Circle(3077) = {3007, 3000, 3004};
Circle(3078) = {3004, 3000, 3008};
Circle(3079) = {3008, 3000, 3003};
Line Loop(3080) = {3067, 3066};
Plane Surface(3081) = {3080};
Line Loop(3082) = {3071, 3068, 3069, 3070};
Plane Surface(3083) = {3080, 3082};
Line Loop(3084) = {3073, 3077, 3068};
Ruled Surface(3085) = {3084};
Line Loop(3086) = {3073, -3076, -3069};
Ruled Surface(3087) = {3086};
Line Loop(3088) = {3077, -3071, -3074};
Ruled Surface(3089) = {3088};
Line Loop(3090) = {3076, 3074, -3070};
Ruled Surface(3091) = {3090};
Line Loop(3092) = {3075, 3079, 3070};
Ruled Surface(3093) = {3092};
Line Loop(3094) = {3069, -3079, 3072};
Ruled Surface(3095) = {3094};
Line Loop(3096) = {3072, -3068, 3078};
Ruled Surface(3097) = {3096};
Line Loop(3098) = {3078, -3075, 3071};
Ruled Surface(3099) = {3098};


Physical Surface(3020)={3081};
Physical Surface(3021)={3083};
Physical Surface(3022)={3085};
Physical Surface(3023)={3087};
Physical Surface(3024)={3089};
Physical Surface(3025)={3091};
Physical Surface(3026)={3093};
Physical Surface(3027)={3095};
Physical Surface(3028)={3097};
Physical Surface(3029)={3099};

Surface Loop(3100) = {3085, 3087, 3091, 3089, 3083, 3081};
Volume(3101) = {207, 209, 211, 213, 215, 217, 219, 221, 223, 3100};
Surface Loop(3102) = {3083, 3081, 3095, 3093, 3099, 3097};
Volume(3103) = {1036, 2064, 3102};

Physical Volume(12) = {3101};
Physical Volume(13) = {3103};


//OUTER SURFACE############################################################################################################################################################################
DefineConstant[ out_r = {40*mm, Label "radius of the maxwell surface", Path "Gmsh/Parameters"}];
DefineConstant[ out_res = {5*mm, Label "inner resolution of the maxwell surface", Path "Gmsh/Parameters"}];


Point(4001) = {out_r,0,0,out_res};
Point(4002) = {-out_r,0,0,out_res};
Point(4003) = {0,out_r,0,out_res};
Point(4004) = {0,-out_r,0,out_res};
Point(4005) = {0,0,out_r,out_res};
Point(4006) = {0,0,-out_r,out_res};

Circle(4104) = {4002, 3000, 4003};
Circle(4105) = {4003, 3000, 4001};
Circle(4106) = {4001, 3000, 4004};
Circle(4107) = {4004, 3000, 4002};
Circle(4108) = {4002, 3000, 4006};
Circle(4109) = {4006, 3000, 4001};
Circle(4110) = {4001, 3000, 4005};
Circle(4111) = {4005, 3000, 4002};
Circle(4112) = {4005, 3000, 4004};
Circle(4113) = {4004, 3000, 4006};
Circle(4114) = {4006, 3000, 4003};
Circle(4115) = {4003, 3000, 4005};

Line Loop(4116) = {4112, 4107, -4111};
Ruled Surface(4117) = {4116};
Line Loop(4118) = {4111, 4104, 4115};
Ruled Surface(4119) = {4118};
Line Loop(4120) = {4115, -4110, -4105};
Ruled Surface(4121) = {4120};
Line Loop(4122) = {4110, 4112, -4106};
Ruled Surface(4123) = {4122};
Line Loop(4124) = {4113, 4109, 4106};
Ruled Surface(4125) = {4124};
Line Loop(4126) = {4108, -4113, 4107};
Ruled Surface(4127) = {4126};
Line Loop(4128) = {4109, -4105, -4114};
Ruled Surface(4129) = {4128};
Line Loop(4130) = {4114, -4104, 4108};
Ruled Surface(4131) = {4130};
Surface Loop(4132) = {4119, 4117, 4123, 4121, 4129, 4125, 4127, 4131};
Surface Loop(4133) = {3089, 3085, 3087, 3091, 3093, 3099, 3097, 3095};
Volume(4134) = {4132, 4133};

Physical Surface(4000) = {4117};
Physical Surface(4001) = {4119};
Physical Surface(4002) = {4121};
Physical Surface(4003) = {4123};

Physical Surface(4004) = {4125};
Physical Surface(4005) = {4127};
Physical Surface(4006) = {4129};
Physical Surface(4007) = {4131};

Physical Volume(14) = {4134};
