/*********************************************************************/
/*                     I.B.M. CONFIDENTIAL                           */
/*      (c) COPYRIGHT IBM CORP. 2005 ALL RIGHTS RESERVED.            */
/*                                                                   */
/*                LICENSED MATERIALS-PROPERTY OF IBM.                */
/*                                                                   */
/*********************************************************************/

/*
 * Version: $Id: ft.cpp,v 1.36 2007/11/05 21:31:47 vonpraun Exp $
 * Authors: Ganesh Bikshandi, Christoph von Praun
 */

#ifndef FT_Z
#define FT_Z 0
#endif

#if (FT_Z == 1)
#include "ft_z.cpp"
#else
#include "ft_x.cpp"
#endif
