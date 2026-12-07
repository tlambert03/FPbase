import Highcharts from "highcharts"

// FPbase has no dark mode: stop Highcharts (v13+) from following the OS color scheme
Highcharts.setOptions({ palette: { colorScheme: "light" } })

export default Highcharts
