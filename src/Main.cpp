// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <iostream>
using std::cout;
using std::endl;

#include <vector>
using std::vector;

#include "MPM.h"
#include "Output.h"
#include"Logger.h"

int main(int argc, char **argv)
{
	// logger open
	Logger::init("mpm.log");

	try
    {
		// print splash
		Output::welcomeScreen();

		// create a mpm instance
		MPM mpm;

		// read the input file
		mpm.readInputFile(argc,argv);

		// create the model
		mpm.createModel();

		// solve the problem in time
		mpm.solve();

		// save state
		mpm.saveState();

		// finish the program
		mpm.end();
	}
    catch (...)
    {
        Logger::error("Bad model creation: please verify the input file", false);
        Output::farewellScreen();
        Logger::close();
        return EXIT_FAILURE;
    }

	return 0;
}
