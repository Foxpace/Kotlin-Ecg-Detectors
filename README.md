<p align="center">
  <img src="docs/images/readme/icon.svg" width="132" alt="ECG R-wave detectors for Kotlin icon">
</p>

<h1 align="center">ECG R-wave detectors for Kotlin</h1>

<p align="center">
  Find R peaks in a complete ECG recording or a live stream on the JVM.
</p>

<p align="center">
  <img alt="Language Kotlin" src="https://img.shields.io/badge/Language-Kotlin-7F52FF?logo=kotlin&amp;logoColor=white">
  <img alt="Build Gradle" src="https://img.shields.io/badge/Build-Gradle-02303A?logo=gradle&amp;logoColor=white">
  <a href="LICENSE"><img alt="License GPL v3" src="https://img.shields.io/badge/License-GPL%20v3-228363"></a>
</p>

## The idea

A saved recording gives you the whole signal up front. A live sensor gives you one sample at a time. Choose the API that matches how you receive the data and supply the sampling frequency in hertz.

| Input | API | Detectors |
| --- | --- | --- |
| A complete `DoubleArray` | [Detectors](kotlin_ecg_detectors/src/main/java/com/motionapps/kotlin_ecg_detectors/Detectors.kt) | Hamilton, Christov, Engelse and Zeelenberg, Pan and Tompkins, two moving averages, matched filter |
| One sample per call | [Real-time detectors](kotlin_ecg_detectors/src/main/java/com/motionapps/kotlin_ecg_detectors/realtime) | Engelse and Zeelenberg, Pan and Tompkins |

The [C++ project](https://github.com/Foxpace/Cpp_Ecg_Detectors) implements both streaming algorithms.

## Installation

Replace `Tag` with a version from [JitPack](https://jitpack.io/#Foxpace/Kotlin-Ecg-Detectors).

### Gradle

```groovy
repositories {
    maven { url 'https://jitpack.io' }
}

dependencies {
    implementation 'com.github.Foxpace:Kotlin-Ecg-Detectors:Tag'
}
```

### Maven

```xml
<repositories>
    <repository>
        <id>jitpack.io</id>
        <url>https://jitpack.io</url>
    </repository>
</repositories>
```

```xml
<dependency>
    <groupId>com.github.Foxpace</groupId>
    <artifactId>Kotlin-Ecg-Detectors</artifactId>
    <version>Tag</version>
</dependency>
```

## Process a recording

```kotlin
import com.motionapps.kotlin_ecg_detectors.Detectors

fun findPeaks(samples: DoubleArray, sampleRateHz: Double): Array<Int> =
    Detectors(sampleRateHz).engzeeDetector(samples)
```

## Process a stream

```kotlin
import com.motionapps.kotlin_ecg_detectors.realtime.DetectorEngZeeRealTime

fun trackPeaks(samples: Sequence<Double>, sampleRateHz: Double, onPeak: (Int) -> Unit) {
    val detector = DetectorEngZeeRealTime(sampleRateHz)
    for (sample in samples) {
        val index = detector.processSample(sample)
        if (index != -1) onPeak(index)
    }
}
```

A return value of `-1` means there is no new detection. Peak indices can arrive out of order. Sort them if you need chronological output. Call `reset()` before reusing a detector for another recording at the same sampling rate.

## Credits and limitations

This Kotlin port is based on [py-ecg-detectors](https://github.com/berndporr/py-ecg-detectors) by Luis Howell and Bernd Porr ([DOI 10.5281/zenodo.3353396](https://doi.org/10.5281/zenodo.3353396), GPL-3.0). This project is independent of the original authors.

- [Sambit Paul’s jDSP](https://github.com/psambit9791/jDSP) provides signal processing utilities ([DOI 10.5281/zenodo.3951042](https://doi.org/10.5281/zenodo.3951042), MIT).
- [Bernd Porr’s iirj](https://github.com/berndporr/iirj) provides IIR filters under Apache 2.0.

Each detector cites its algorithm in the source. Filtering and rounding differences can affect the results. This port omits the stationary wavelet transform detector, heart rate variability analysis, and a validation suite.

## License

[GNU General Public License v3.0](LICENSE)
