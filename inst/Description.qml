import QtQuick
import JASP.Module

Description
{
	name		: "jaspDiagnosticAccuracy"
	title		: qsTr("Diagnostic Accuracy")
	description	: qsTr("ROC curves and diagnostic accuracy")
	version		: "0.2.0"
	author		: "onetrickpony1"
	maintainer	: "onetrickpony1 <311002920+onetrickpony1@users.noreply.github.com>"
	website		: "https://github.com/onetrickpony1/jaspDiagnosticAccuracy"
	license		: "GPL (>= 3)"
	icon		: "diagnosticAccuracy.svg"
	preloadData	: true
	requiresData: true

	GroupTitle
	{
		title:	qsTr("Classical")
		icon:	"diagnosticAccuracy.svg"
	}
	Analysis
	{
		title	: qsTr("ROC Curve")
		menu	: qsTr("ROC Curve")
		func: "rocCurve"
		qml: "RocCurve.qml"
	}

	Separator {}

	GroupTitle
	{
		title:	qsTr("Bayesian")
		icon:	"diagnosticAccuracy.svg"
	}
	Analysis
	{
		title	: qsTr("Bayesian ROC Curve (experimental)")
		menu	: qsTr("ROC Curve (experimental)")
		func: "rocCurveBayesian"
		qml: "RocCurveBayesian.qml"
	}
}
